"""Create offline research-only RTPLAN candidates from a matched phantom RTPLAN/log."""

from __future__ import annotations

import hashlib
import inspect
from copy import deepcopy
from datetime import datetime, timezone

import numpy as np
import pydicom
from pydicom.datadict import dictionary_VR, tag_for_keyword
from pydicom.dataset import Dataset, FileDataset, FileMetaDataset
from pydicom.sequence import Sequence
from pydicom.uid import ExplicitVRLittleEndian, RTPlanStorage, generate_uid

from . import __version__
from .coordinate_transform import (
    KINDS,
    circular_delta,
    device_keys,
    static_check,
)
from .parse_rtplan import DIRECTIONS, SCALARS, indexed, validate_plan


def digest(path):
    with open(path, "rb") as f:
        sha = hashlib.sha256()
        for block in iter(lambda: f.read(1024 * 1024), b""):
            sha.update(block)
        return sha.hexdigest()


def load_npz(path):
    with np.load(path, allow_pickle=False) as f:
        return {k: f[k] for k in f.files}


def copy_tags(src, dest, tags):
    for tag in tags:
        if tag in src:
            # pydicom 2.4 DataElements may point back to their parent Dataset.
            # Rebuild only selected values so no parent graph or private data is copied.
            elem = src[tag]
            if elem.tag.is_private:
                continue
            if elem.VR == "SQ":
                value = Sequence()
                for old in elem.value:
                    new = Dataset()
                    copy_tags(old, new, old.keys())
                    value.append(new)
            else:
                value = deepcopy(elem.value)
            dest.add_new(elem.tag, elem.VR, value)


def item(**kw):
    d = Dataset()
    for k, v in kw.items():
        setattr(d, k, v)
    return d


def ds_string(value):
    """Bound DS to 16 characters; use decimal strings, no unbounded float repr."""
    value = float(value)
    if not np.isfinite(value):
        raise ValueError("Nonfinite DICOM decimal")
    s = format(value, ".12g")
    if len(s) > 16:
        s = format(value, ".10g")
    if len(s) > 16:
        raise ValueError("DICOM decimal overflow")
    return s


def format_scalar(tag, value):
    """DS is textual; FL/FD must be numeric binary floating point."""
    vr = dictionary_VR(tag_for_keyword(tag))
    if not np.isfinite(float(value)):
        raise ValueError(f"Nonfinite {tag}")
    if vr in ("FL", "FD"):
        return float(value)
    if vr == "DS":
        return ds_string(value)
    raise ValueError(f"Unsupported static scalar VR {vr} for {tag}")


def save_research_dicom(ds, path):
    """Write explicit-VR little-endian Part 10 using pydicom 2.x or 3.x API."""
    if ds.file_meta.TransferSyntaxUID != ExplicitVRLittleEndian:
        raise ValueError("Research writer requires Explicit VR Little Endian")
    if "enforce_file_format" in inspect.signature(pydicom.dcmwrite).parameters:
        pydicom.dcmwrite(path, ds, enforce_file_format=True)
    else:
        # pydicom 2.x requires legacy encoding properties to agree with the file meta.
        ds.is_little_endian = True
        ds.is_implicit_VR = False
        pydicom.dcmwrite(path, ds, write_like_original=False)


def rotation_directions(values, cw_sign):
    """Shortest local motion, with the CW sense established from the source beam."""
    a = np.asarray([float(ds_string(v % 360.0)) % 360.0 for v in values])
    d = circular_delta(a[1:], a[:-1])
    if np.any(np.isclose(np.abs(d), 180.0, rtol=0, atol=1e-7)):
        raise ValueError("Ambiguous gantry rotation between adjacent snapshots")
    return a, np.concatenate(
        (np.where(d == 0, "NONE", np.where(d * cw_sign > 0, "CW", "CC")), ["NONE"])
    )


def source_gantry_sense(plan):
    a = plan["gantry_deg"]
    d = circular_delta(a[1:], a[:-1])
    directions = plan["gantry_direction"][:-1]
    signs = set()
    for delta, direction in zip(d, directions):
        if abs(delta) < 1e-8:
            if direction != "NONE":
                raise ValueError("Source gantry equal-angle non-NONE rotation is ambiguous")
        else:
            if direction not in ("CW", "CC") or abs(delta) >= 180.0 - 1e-7:
                raise ValueError(
                    "Source gantry rotation direction cannot establish short-arc sense"
                )
            signs.add(int(np.sign(delta)) * (1 if direction == "CW" else -1))
    if len(signs) != 1:
        raise ValueError("Need consistent moving gantry in template to establish CW/CC sense")
    # IEC gantry CW increases angle. Refuse a conflicting template, rather than infer a different convention.
    if signs != {1}:
        raise ValueError(
            "Source gantry direction conflicts with increasing IEC gantry angle for CW"
        )
    return 1


def template_parameters(source, beam_number, fraction_group, plan, pm):
    beams, groups = validate_plan(source)
    b, fg = beams[beam_number], groups[fraction_group]
    if b.get("BeamType") != "DYNAMIC":
        raise ValueError("First research writer supports dynamic photon plans only")
    for k in ("NumberOfWedges", "NumberOfCompensators", "NumberOfBlocks", "NumberOfBoli"):
        if int(b.get(k, 0) or 0):
            raise ValueError(f"Unsupported beam modifier {k}")
    for k in (
        "WedgeSequence",
        "CompensatorSequence",
        "BlockSequence",
        "ApplicatorSequence",
        "ReferencedBolusSequence",
        "GeneralAccessorySequence",
        "EnhancedRTBeamLimitingDeviceSequence",
        "ReferencedReferenceImageSequence",
    ):
        if b.get(k) and k != "ReferencedReferenceImageSequence":
            raise ValueError(f"Unsupported beam geometry/accessory {k}")
    # Fail closed for unrecognized public CP elements; known derived dose/ref/surface fields are deliberately not copied.
    supported = (
        set(SCALARS.values())
        | set(DIRECTIONS.values())
        | {
            "ControlPointIndex",
            "CumulativeMetersetWeight",
            "BeamLimitingDevicePositionSequence",
            "IsocenterPosition",
            "ReferencedDoseReferenceSequence",
            "ReferencedDoseSequence",
            "ReferencedReferenceImageSequence",
            "SurfaceEntryPoint",
            "ExternalContourEntryPoint",
            "SourceToExternalContourDistance",
        }
    )
    for cp in b.ControlPointSequence:
        for e in cp:
            if not e.tag.is_private and e.keyword not in supported:
                raise ValueError(f"Unsupported public source CP element {e.keyword or e.tag}")
    isocenter = plan["isocenter_patient_mm"]
    if not np.isfinite(isocenter).all() or not np.allclose(
        isocenter, isocenter[0], rtol=0, atol=1e-8
    ):
        raise ValueError("Need known constant patient-coordinate isocenter")
    fixed = {}
    for k, tag in SCALARS.items():
        if k in ("gantry_deg", "collimator_deg", "couch_rotation_deg", "dose_rate_set", "ssd_mm"):
            continue
        v = static_check(plan[k], "template " + k, angular=k.endswith("_deg"))
        if v is not None:
            fixed[tag] = format_scalar(tag, v)
    for k, tag in DIRECTIONS.items():
        if k in ("gantry_direction", "collimator_direction", "couch_direction"):
            continue
        if np.any(~np.isin(plan[k][:-1], ("", "NONE"))):
            raise ValueError(f"Unsupported nonstatic {tag}")
        if np.any(plan[k] != ""):
            fixed[tag] = "NONE"
    if "NominalBeamEnergy" not in fixed:
        raise ValueError("Missing nominal beam energy")
    if not pm.get("source_axis_distance_mm") or not b.get("TreatmentMachineName"):
        raise ValueError("Template must specify SAD and treatment machine")
    # Dose rate is a planned setpoint, not reconstructed time or dose rate. Keep only constant original values.
    rate = plan["dose_rate_set"]
    if np.isfinite(rate).all() and np.allclose(rate, rate[0], atol=1e-8, rtol=0):
        fixed["DoseRateSet"] = ds_string(rate[0])
    fixed["IsocenterPosition"] = [ds_string(x) for x in isocenter[0]]
    return b, fg, fixed, source_gantry_sense(plan)


def check_source_identity(source):
    for tag in ("StudyInstanceUID", "SOPInstanceUID", "RTPlanGeometry"):
        if not source.get(tag):
            raise ValueError(f"Template missing {tag}")
    if source.RTPlanGeometry == "PATIENT" and not source.get("ReferencedStructureSetSequence"):
        raise ValueError("PATIENT plan missing original structure set reference")
    if source.RTPlanGeometry not in ("PATIENT", "TREATMENT_DEVICE"):
        raise ValueError("Unsupported RTPlanGeometry")


def create_plan(source, beam_number, fraction_group, plan, pm, mapped, kind):
    """New isolated single-beam RP. Does not send, import, or approve any DICOM object."""
    if kind not in KINDS:
        raise ValueError("Unknown reconstruction kind")
    b, fg, fixed, cw_sign = template_parameters(source, beam_number, fraction_group, plan, pm)
    check_source_identity(source)
    d = Dataset()
    copy_tags(
        source,
        d,
        (
            "SpecificCharacterSet",
            "PatientName",
            "PatientID",
            "PatientBirthDate",
            "PatientSex",
            "IssuerOfPatientID",
            "StudyInstanceUID",
            "StudyDate",
            "StudyTime",
            "ReferringPhysicianName",
            "StudyID",
            "AccessionNumber",
            "FrameOfReferenceUID",
            "PositionReferenceIndicator",
            "RTPlanGeometry",
            "ReferencedStructureSetSequence",
            "PatientPosition",
            "PatientIdentityRemoved",
            "DeidentificationMethod",
            "DeidentificationMethodCodeSequence",
            "LongitudinalTemporalInformationModified",
        ),
    )
    for k in (
        "PatientName",
        "PatientID",
        "PatientBirthDate",
        "PatientSex",
        "StudyDate",
        "StudyTime",
        "ReferringPhysicianName",
        "StudyID",
        "AccessionNumber",
    ):
        if k not in d:
            setattr(d, k, "")
    d.OperatorsName = ""
    if "FrameOfReferenceUID" in d and "PositionReferenceIndicator" not in d:
        d.PositionReferenceIndicator = ""
    d.SOPClassUID = RTPlanStorage
    d.SOPInstanceUID = generate_uid()
    d.SeriesInstanceUID = generate_uid()
    d.Modality = "RTPLAN"
    d.SeriesNumber = 900
    d.InstanceNumber = 1
    d.SeriesDescription = "EXPERIMENTAL LOG DOSE RESEARCH - NOT FOR TREATMENT"
    d.Manufacturer = "Dosimetry Toolkit"
    d.SoftwareVersions = __version__
    d.PlanIntent = "RESEARCH"
    d.RTPlanLabel = "LOG_" + kind.upper() + "_MC"  # <= 16 chars
    d.RTPlanName = f"Experimental log-{kind} for offline Monte Carlo research"
    d.RTPlanDescription = "UNVALIDATED RESEARCH COPY ONLY. NOT FOR DELIVERY OR CLINICAL DECISIONS."
    now = datetime.now(timezone.utc)
    d.RTPlanDate, d.RTPlanTime = now.strftime("%Y%m%d"), now.strftime("%H%M%S")
    d.InstanceCreationDate, d.InstanceCreationTime = d.RTPlanDate, d.RTPlanTime
    d.ApprovalStatus = "UNAPPROVED"
    setup = indexed(source.get("PatientSetupSequence", []), "PatientSetupNumber")
    if "ReferencedPatientSetupNumber" in b or setup:
        if "ReferencedPatientSetupNumber" in b:
            number = int(b.ReferencedPatientSetupNumber)
        elif len(setup) == 1:
            number = next(iter(setup))
        else:
            raise ValueError("Ambiguous source patient setup")
        if number not in setup:
            raise ValueError("Source beam patient setup reference is missing")
        # Only geometry-related setup fields, not arbitrary source metadata.
        st = Dataset()
        copy_tags(
            setup[number],
            st,
            (
                "PatientSetupNumber",
                "PatientPosition",
                "PatientAdditionalPosition",
                "SetupTechnique",
                "TableTopVerticalSetupDisplacement",
                "TableTopLongitudinalSetupDisplacement",
                "TableTopLateralSetupDisplacement",
            ),
        )
        d.PatientSetupSequence = Sequence([st])
    rb = Dataset()
    copy_tags(
        b,
        rb,
        (
            "BeamNumber",
            "BeamType",
            "RadiationType",
            "TreatmentDeliveryType",
            "TreatmentMachineName",
            "PrimaryDosimeterUnit",
            "SourceAxisDistance",
            "BeamLimitingDeviceSequence",
            "ReferencedPatientSetupNumber",
            "HighDoseTechniqueType",
            "PrimaryFluenceModeSequence",
        ),
    )
    rb.BeamName = "LOG_" + kind.upper()
    rb.BeamDescription = "Research reconstruction, no treatment delivery"
    for k in ("NumberOfWedges", "NumberOfCompensators", "NumberOfBlocks", "NumberOfBoli"):
        setattr(rb, k, 0)
    mu = mapped["cumulative_mu_" + kind]
    # Use actual observed total MU in the fraction reference. CP weights share a final value of 1.
    weights = mu / mu[-1]
    weight_strings = [ds_string(x) for x in weights]
    if np.any((np.diff(weights) > 0) & (np.diff(np.array(weight_strings, float)) <= 0)):
        raise ValueError("DICOM DS weight precision collapses a positive MU interval")
    angles, directions = rotation_directions(mapped["gantry_deg_" + kind], cw_sign)
    keys = device_keys(plan)
    device_names = {axis: key[len("device_") : -len("_positions_mm")] for axis, key in keys.items()}
    # C.8.8.14: all devices at CP0. At later CPs, only devices varying
    # anywhere in this beam. Compare the serialized values to avoid false motion.
    variable = set()
    for axis, key in keys.items():
        positions = mapped[key + "_" + kind]
        if np.any(positions != positions[0]):
            first = [ds_string(x) for x in positions[0]]
            if any([ds_string(x) for x in row] != first for row in positions[1:]):
                variable.add(axis)
    seq = []
    for i, w in enumerate(weight_strings):
        cp = item(
            ControlPointIndex=i,
            CumulativeMetersetWeight=w,
            GantryAngle=ds_string(angles[i]),
            GantryRotationDirection=str(directions[i]),
            BeamLimitingDeviceAngle=ds_string(mapped["collimator_deg_" + kind][i]),
            BeamLimitingDeviceRotationDirection="NONE",
            PatientSupportAngle=ds_string(mapped["couch_rotation_deg_" + kind][i]),
            PatientSupportRotationDirection="NONE",
        )
        for tag, value in fixed.items():
            setattr(cp, tag, value)
        devices = [
            item(
                RTBeamLimitingDeviceType=device_names[axis],
                LeafJawPositions=[ds_string(x) for x in mapped[key + "_" + kind][i]],
            )
            for axis, key in keys.items()
            if i == 0 or axis in variable
        ]
        if devices:
            cp.BeamLimitingDevicePositionSequence = Sequence(devices)
        seq.append(cp)
    rb.NumberOfControlPoints = len(seq)
    rb.FinalCumulativeMetersetWeight = "1"
    rb.ControlPointSequence = Sequence(seq)
    d.BeamSequence = Sequence([rb])
    # Single beam, one reconstructed fraction; do not carry stale dose coefficients or prescribed fraction doses.
    ref = item(ReferencedBeamNumber=int(beam_number), BeamMeterset=ds_string(mu[-1]))
    d.FractionGroupSequence = Sequence(
        [
            item(
                FractionGroupNumber=int(fraction_group),
                NumberOfFractionsPlanned=1,
                NumberOfBeams=1,
                NumberOfBrachyApplicationSetups=0,
                ReferencedBeamSequence=Sequence([ref]),
            )
        ]
    )
    d.remove_private_tags()
    fm = FileMetaDataset()
    fm.MediaStorageSOPClassUID = RTPlanStorage
    fm.MediaStorageSOPInstanceUID = d.SOPInstanceUID
    fm.TransferSyntaxUID = ExplicitVRLittleEndian
    return FileDataset(None, d, file_meta=fm, preamble=b"\0" * 128)
