"""Narrow compatibility checks for the toolkit's existing research proxies."""

from __future__ import annotations

from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pydicom
from pydicom.uid import ExplicitVRLittleEndian, generate_uid

from .compare_plan_log import metrics
from .coordinate_transform import device_keys, read_profile
from .inputs import PROFILE, dump, read_plan, reference
from .parse_rtplan import indexed, read_beam, validate_plan
from .reconstruct_rtplan import (
    copy_tags,
    digest,
    rotation_directions,
    save_research_dicom,
    template_parameters,
)
from .validate_full_rtplan import validate_full
from .validate_rtplan import validate_common

# Explicitly scoped to the conventional phantom records supported here.
CONTEXT = (
    "SpecificCharacterSet",
    "PatientName",
    "PatientID",
    "IssuerOfPatientID",
    "PatientBirthDate",
    "PatientSex",
    "PatientIdentityRemoved",
    "DeidentificationMethod",
    "DeidentificationMethodCodeSequence",
    "LongitudinalTemporalInformationModified",
    "StudyInstanceUID",
    "StudyDate",
    "StudyTime",
    "StudyID",
    "AccessionNumber",
    "ReferringPhysicianName",
    "FrameOfReferenceUID",
    "PositionReferenceIndicator",
    "ReferencedStructureSetSequence",
)
TYPE2 = (
    "PatientName",
    "PatientBirthDate",
    "PatientSex",
    "StudyDate",
    "StudyTime",
    "StudyID",
    "AccessionNumber",
    "ReferringPhysicianName",
    "PositionReferenceIndicator",
)
PROTECTED = ("BeamSequence", "PatientSetupSequence", "FractionGroupSequence")


def validate_context(plan, source, kind, grid):
    """Keep shared study metadata distinct from series, instance and approval."""
    suffix = "TPS_PROXY" if grid == "proxy" else "FULL_MC"
    if (
        plan.RTPlanLabel != f"LOG_{kind[0].upper()}_{suffix}"
        or plan.get("PlanIntent") != "RESEARCH"
    ):
        raise ValueError("Wrong plan kind, representation or research intent")
    if plan.RTPlanLabel == source.get("RTPlanLabel"):
        raise ValueError("Research label collides with reference")
    for key in CONTEXT:
        if key in TYPE2 and not source.get(key) and key in plan and not plan.get(key):
            continue
        if plan.get(key) != source.get(key):
            raise ValueError(f"Reference context mismatch for {key}")
    if plan.get("RTPlanGeometry") != "PATIENT":
        raise ValueError("Plan geometry changed")
    original = {
        source.StudyInstanceUID,
        source.FrameOfReferenceUID,
        source.SeriesInstanceUID,
        source.SOPInstanceUID,
        source.ReferencedStructureSetSequence[0].ReferencedSOPInstanceUID,
    }
    if len(original | {plan.SOPInstanceUID, plan.SeriesInstanceUID}) != len(original) + 2:
        raise ValueError("Derived UIDs must be new and distinct")
    for key in (
        "ReviewDate",
        "ReviewTime",
        "ReviewerName",
        "ReferencedRTPlanSequence",
        "ToleranceTableSequence",
        0x00440110,
    ):
        if key in plan:
            raise ValueError("Unexpected review or external reference on research RP")
    validate_common(plan, source)


def require_arc(source, number, group, plan, pm):
    """Screen the template before any plan is written."""
    b, _, _, _ = template_parameters(source, number, group, plan, pm)
    setups = indexed(source.get("PatientSetupSequence", []), "PatientSetupNumber")
    setup = setups.get(b.get("ReferencedPatientSetupNumber"))
    if setup is None or not setup.get("PatientPosition"):
        raise ValueError(f"Beam {number} needs a referenced setup with a known patient position")
    if b.get("TreatmentDeliveryType", "TREATMENT") != "TREATMENT":
        raise ValueError("Only complete phantom treatment arcs supported")
    if not (float(b.SourceAxisDistance) > 0 and plan["energy_nominal_mev"][0] > 0):
        raise ValueError("Invalid SAD or beam energy")
    if not np.all(np.diff(plan["normalized_meterset"]) > 0):
        raise ValueError(f"Beam {number} has repeated reference weights")
    _, dirs = rotation_directions(plan["gantry_deg"], 1)
    if (
        dirs[0] not in ("CW", "CC")
        or np.any(dirs[:-1] != dirs[0])
        or not np.array_equal(dirs, plan["gantry_direction"])
    ):
        raise ValueError(f"Beam {number} must be a single-direction arc")
    widths = np.array([5.0] * 14 + [2.5] * 32 + [5.0] * 14)
    expected = np.r_[-110.0, -110.0 + np.cumsum(widths)]
    if not np.allclose(plan["device_MLCX_boundaries_mm"], expected, rtol=0, atol=1e-6):
        raise ValueError("Requires centred HD120 leaf boundaries")


def _legacy_arrays(proxy, source, kind, fg):
    """Check dynamic agreement with the template before allowing association.

    The old proxy itself supplies the arrays for serialization checks. Only a
    separate replay using local logs can test the original reconstruction.
    """
    guards = read_profile(PROFILE)["diagnostic_guards"]
    beams, groups = validate_plan(proxy)
    _, src_groups = validate_plan(source)
    if fg not in src_groups or len(groups) != 1:
        raise ValueError("Fraction group mismatch")
    expected = indexed(src_groups[fg].ReferencedBeamSequence, "ReferencedBeamNumber")
    if set(expected) != set(beams) or len(beams) < 2:
        raise ValueError("Reference and proxy beam sets differ")
    arrays, errors = {}, {}
    for n in beams:
        base, pm = read_beam(source, n, fg)
        observed, om = read_beam(proxy, n, fg)
        require_arc(source, n, fg, base, pm)
        require_arc(proxy, n, fg, observed, om)
        if pm["control_point_count"] != om["control_point_count"] or not np.allclose(
            base["normalized_meterset"], observed["normalized_meterset"], rtol=0, atol=1e-9
        ):
            raise ValueError(f"Beam {n} control point grid mismatch")
        if not np.array_equal(base["gantry_direction"], observed["gantry_direction"]):
            raise ValueError("Arc directions differ")
        if (
            abs(om["beam_mu_per_fraction"] / pm["beam_mu_per_fraction"] - 1)
            > guards["max_relative_mu_difference"]
        ):
            raise ValueError(f"Beam {n} meterset mismatch")
        if not np.allclose(
            observed["dose_rate_set"], base["dose_rate_set"], rtol=0, atol=1e-7, equal_nan=True
        ):
            raise ValueError(f"Beam {n} dose rate setpoint mismatch")
        devices = device_keys(base)
        if devices != device_keys(observed):
            raise ValueError("Beam limiting devices differ")
        errors[str(n)] = {}
        for key, guard in [
            ("gantry_deg", "max_gantry_rms_deg"),
            (devices["X"], "max_jaw_rms_mm"),
            (devices["Y"], "max_jaw_rms_mm"),
            (devices["MLCX"], "max_mlc_rms_mm"),
        ]:
            score = metrics(observed[key], base[key], key == "gantry_deg")
            if score["rms"] > guards[guard] or not np.isfinite(score["rms"]):
                raise ValueError(f"Beam {n} {key} mismatch")
            errors[str(n)][key] = score
        fields = (
            "cumulative_mu",
            "gantry_deg",
            "collimator_deg",
            "couch_rotation_deg",
            *devices.values(),
        )
        arrays[n] = {k + "_" + kind: observed[k] for k in fields}
        arrays[n].update(
            snapshot=observed["control_point_index"],
            device_MLCX_boundaries_mm=observed["device_MLCX_boundaries_mm"],
        )
    return arrays, errors


def _raw_sequences(path):
    d = pydicom.dcmread(path)
    result = {}
    for key in PROTECTED:
        element = d.get_item(pydicom.datadict.tag_for_keyword(key))
        if not isinstance(element.value, bytes):
            raise ValueError("Expected defined-length sequences from the toolkit writer")
        result[key] = element.value
    return result


def match_proxy(proxy_path, reference_path, stage):
    """Reproduce the successful legacy conversion. No arbitrary treatment-plan edit."""
    before = [digest(p) for p in (proxy_path, reference_path)]
    source = reference(reference_path)
    proxy = read_plan(proxy_path)
    kinds = {"LOG_E_TPS_PROXY": "expected", "LOG_A_TPS_PROXY": "actual"}
    kind = kinds.get(proxy.get("RTPlanLabel"))
    if (
        not kind
        or proxy.get("Manufacturer") != "Dosimetry Toolkit"
        or proxy.get("ApprovalStatus") != "UNAPPROVED"
        or proxy.get("PlanIntent") not in (None, "RESEARCH")
        or proxy.file_meta.TransferSyntaxUID != ExplicitVRLittleEndian
        or "NOT FOR DELIVERY" not in str(proxy.get("RTPlanDescription", ""))
    ):
        raise ValueError(
            "Only a labelled, unapproved Dosimetry Toolkit research proxy is supported"
        )
    validate_common(proxy)
    if proxy.get("SpecificCharacterSet") != source.get("SpecificCharacterSet"):
        raise ValueError("Character sets differ")
    if proxy.get("PositionReferenceIndicator") != source.get("PositionReferenceIndicator"):
        raise ValueError("Position reference indicators differ")
    allowed = set(CONTEXT) | {
        "SOPClassUID",
        "SOPInstanceUID",
        "InstanceCreationDate",
        "InstanceCreationTime",
        "RTPlanGeometry",
        "Modality",
        "Manufacturer",
        "SeriesDescription",
        "OperatorsName",
        "SoftwareVersions",
        "SeriesInstanceUID",
        "SeriesNumber",
        "InstanceNumber",
        "RTPlanLabel",
        "RTPlanName",
        "RTPlanDescription",
        "RTPlanDate",
        "RTPlanTime",
        "PlanIntent",
        "ApprovalStatus",
        *PROTECTED,
    }
    if any(e.keyword not in allowed for e in proxy):
        raise ValueError("Unexpected metadata in existing research proxy")
    _, groups = validate_plan(proxy)
    fg = next(iter(groups))
    arrays, errors = _legacy_arrays(proxy, source, kind, fg)
    raw = _raw_sequences(proxy_path)
    for k in CONTEXT:
        if k in proxy:
            del proxy[k]
    copy_tags(source, proxy, CONTEXT)
    for key in TYPE2:
        if key not in proxy:
            setattr(proxy, key, "")
    proxy.SOPInstanceUID = generate_uid(prefix=None)
    proxy.SeriesInstanceUID = generate_uid(prefix=None)
    proxy.file_meta.MediaStorageSOPInstanceUID = proxy.SOPInstanceUID
    proxy.file_meta.ImplementationVersionName = "PYDICOM " + pydicom.__version__
    proxy.PlanIntent = "RESEARCH"
    now = datetime.now(timezone.utc)
    proxy.RTPlanDate = proxy.InstanceCreationDate = now.strftime("%Y%m%d")
    proxy.RTPlanTime = proxy.InstanceCreationTime = now.strftime("%H%M%S")
    validate_context(proxy, source, kind, "proxy")
    validate_full(proxy, arrays, kind, fg, source, preserve_dose_references=False)
    dest = Path(stage) / f"RP_RESEARCH_TPS_PROXY_{kind}_matched.dcm"
    save_research_dicom(proxy, dest)
    if _raw_sequences(dest) != raw:
        raise ValueError("Beam, setup or fraction group encoding changed")
    written = read_plan(dest)
    validate_context(written, source, kind, "proxy")
    check = validate_full(written, arrays, kind, fg, source, preserve_dose_references=False)
    if before != [digest(p) for p in (proxy_path, reference_path)]:
        raise ValueError("Input changed during association")
    report = {
        "schema": "traj2rp.match.v1",
        "kind": kind,
        "clinical_use": False,
        "log_replay": False,
        "provincial_mc_tested": False,
        "reference_sha256": before[1],
        "proxy_sha256": before[0],
        "unchanged_sequence_bytes": list(PROTECTED),
        "reference_residuals": errors,
        "serialization": check,
        "reference_fractions": int(validate_plan(source)[1][fg].NumberOfFractionsPlanned),
        "output": dest.name,
        "output_sha256": digest(dest),
    }
    (Path(stage) / "match.json").write_text(dump(report), encoding="utf-8")
    return report
