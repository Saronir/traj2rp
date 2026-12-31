"""Deterministic synthetic beam data for exercising both supported input paths.

The files use fictitious geometry. No CT, real log, RTSTRUCT or measured dose is included.
"""

from __future__ import annotations

import struct
from pathlib import Path

import numpy as np
from pydicom.dataset import FileDataset, FileMetaDataset
from pydicom.uid import ExplicitVRLittleEndian, RTPlanStorage, RTStructureSetStorage, generate_uid

from .inputs import AXIS_IDS, SAMPLES, dump, init_case
from .reconstruct_rtplan import ds_string, item, save_research_dicom


def _vostl(path, values, uid, number):
    n = len(values)
    head = struct.pack(
        "<16s16s40i", b"VOSTL", b"5.0", 1024, 20, 16, *AXIS_IDS, *SAMPLES, 3, 1, 0, n, 3
    )
    fields = [
        "Patient ID\tSYNTHETIC",
        "Plan Name\tDEMO",
        f"Plan UID\t{uid}",
        f"Planned MU\t{values[-1, 12, 0]}",
        "Remaining MU\t0",
        "Energy\t6X",
        f"Beam Name\tARC{number}",
    ]
    head = (head + ("\r\n".join(fields) + "\r\n").encode("ascii")).ljust(1024, b"\0")
    sub = struct.pack("<iffi512s32x", 0, float(values[-1, 12, 0]), 0.0, 0, f"ARC{number}".encode())
    path.write_bytes(head + sub + values.astype("<f4").tobytes())


def _arrays(folder, values):
    n = len(values)
    data = {"snapshot": np.arange(n), "time_s": np.arange(n) * 0.02, "leaf_ids": np.arange(1, 121)}
    meta = dict(
        schema="dosimetry.trajectory.v1",
        log_version=5.0,
        truncated=False,
        subbeam_count=1,
        axis_scale_code=3,
        mlc_model_code=3,
        mlc_leaf_count=120,
        sampling_interval_ms=20,
        snapshot_count=n,
        axis_enum=AXIS_IDS,
        samples_per_axis=SAMPLES,
    )
    axes = [
        "collimator_deg",
        "gantry_deg",
        "jaw_y1_mm",
        "jaw_y2_mm",
        "jaw_x1_mm",
        "jaw_x2_mm",
        "couch_vertical_mm",
        "couch_longitudinal_mm",
        "couch_lateral_mm",
        "couch_rotation_deg",
        "couch_pitch_deg",
        "couch_roll_deg",
        "mu",
        "beam_hold",
        "control_point",
        "carriage_a_mm",
        "carriage_b_mm",
    ]
    for idx, kind in enumerate(["expected", "actual"]):
        for col, name in enumerate(axes):
            data[name + "_" + kind] = values[:, col, idx].astype(float) * (
                10 if name.endswith("_mm") else 1
            )
        data["mlc_" + kind + "_mm"] = values[:, 17:, idx].astype(float) * 10.0
        meta[kind + "_mu_start"] = 0.0
        meta[kind + "_mu_end"] = float(values[-1, 12, idx])
    folder.mkdir()
    np.savez_compressed(folder / "trajectory.npz", **data)
    (folder / "summary.json").write_text(dump(meta), encoding="utf-8")


def generate(root, large=False):
    root = Path(root)
    (root / "logs").mkdir()
    fm = FileMetaDataset()
    fm.MediaStorageSOPClassUID = RTPlanStorage
    fm.MediaStorageSOPInstanceUID = generate_uid()
    fm.TransferSyntaxUID = ExplicitVRLittleEndian
    d = FileDataset(None, {}, file_meta=fm, preamble=b"\0" * 128)
    d.SOPClassUID = RTPlanStorage
    d.SOPInstanceUID = fm.MediaStorageSOPInstanceUID
    d.SpecificCharacterSet = "ISO_IR 192"
    d.Modality = "RTPLAN"
    d.SeriesInstanceUID, d.StudyInstanceUID, d.FrameOfReferenceUID = (
        generate_uid() for _ in range(3)
    )
    d.PatientID = "PHANTOM_SIM"
    d.PatientName = "EXAMPLE^SYNTHETIC"
    d.PatientBirthDate = d.PatientSex = d.StudyID = d.AccessionNumber = d.ReferringPhysicianName = (
        d.OperatorsName
    ) = ""
    d.StudyDate = d.RTPlanDate = "20260101"
    d.StudyTime = d.RTPlanTime = "120000"
    d.RTPlanLabel = "SIM_ARCS"
    d.RTPlanGeometry = "PATIENT"
    d.Manufacturer = "Synthetic phantom"
    d.PositionReferenceIndicator = "BB"
    d.PlanIntent = "RESEARCH"
    d.ApprovalStatus = "UNAPPROVED"
    d.SeriesNumber = 1
    d.ReferencedStructureSetSequence = [
        item(ReferencedSOPClassUID=RTStructureSetStorage, ReferencedSOPInstanceUID=generate_uid())
    ]
    d.PatientSetupSequence = [
        item(PatientSetupNumber=1, PatientPosition="HFS", SetupTechnique="ISOCENTRIC")
    ]
    d.BeamSequence = []
    refs = []
    bounds = np.r_[-110.0, -110.0 + np.cumsum([5.0] * 14 + [2.5] * 32 + [5.0] * 14)]
    leaf = np.arange(60)
    for j, (couch, col) in enumerate([(0, 45), (315, 315), (45, 45), (90, 315)]):
        num = j + 1
        n = [5651, 2850, 2874, 2998][j] if large else 121 + j * 8
        count = [178, 98, 98, 98][j] if large else 24 + j
        w = np.linspace(0, 1, count)
        total = [1240.0, 605.0, 618.0, 652.0][j] if large else 40.0 + j * 2
        sign = 1 if j in (0, 3) else -1
        angle = 355 + 17 * j + sign * 157 * w
        left = -18 + 4 * np.sin(4 * w[:, None] + leaf / 13 + j)
        right = 24 + 2 * np.cos(5 * w[:, None] + leaf / 8 + j)
        mlc = np.column_stack((left, right))
        x = [-39 - j, 51.0]
        y = [-25.0, 33.0 + j]
        b = item(
            BeamNumber=num,
            BeamName=f"ARC{num}",
            BeamType="DYNAMIC",
            RadiationType="PHOTON",
            PrimaryDosimeterUnit="MU",
            TreatmentDeliveryType="TREATMENT",
            SourceAxisDistance=1000,
            TreatmentMachineName="SIM_ONLY",
            NumberOfControlPoints=count,
            FinalCumulativeMetersetWeight=1,
            NumberOfWedges=0,
            NumberOfCompensators=0,
            NumberOfBoli=0,
            NumberOfBlocks=0,
            ReferencedPatientSetupNumber=1,
            BeamLimitingDeviceSequence=[
                item(RTBeamLimitingDeviceType=k, NumberOfLeafJawPairs=1) for k in ["ASYMX", "ASYMY"]
            ]
            + [
                item(
                    RTBeamLimitingDeviceType="MLCX",
                    NumberOfLeafJawPairs=60,
                    LeafPositionBoundaries=bounds.tolist(),
                )
            ],
            ControlPointSequence=[],
        )
        for i, z in enumerate(w):
            axes = ([("ASYMX", x), ("ASYMY", y)] if i == 0 else []) + [("MLCX", mlc[i])]
            cp = item(
                ControlPointIndex=i,
                CumulativeMetersetWeight=ds_string(z),
                GantryAngle=ds_string(angle[i] % 360),
                GantryRotationDirection=("CW" if sign == 1 else "CC") if i < count - 1 else "NONE",
                BeamLimitingDevicePositionSequence=[
                    item(RTBeamLimitingDeviceType=k, LeafJawPositions=[ds_string(v) for v in a])
                    for k, a in axes
                ],
            )
            if i == 0:
                cp.NominalBeamEnergy = 6
                cp.DoseRateSet = 1400
                cp.IsocenterPosition = [0, 0, 0]
                cp.TableTopVerticalPosition = cp.TableTopLongitudinalPosition = (
                    cp.TableTopLateralPosition
                ) = 0
                cp.TableTopEccentricAngle = 0
                cp.TableTopEccentricRotationDirection = "NONE"
                cp.BeamLimitingDeviceAngle = col
                cp.BeamLimitingDeviceRotationDirection = "NONE"
                cp.PatientSupportAngle = couch
                cp.PatientSupportRotationDirection = "NONE"
            b.ControlPointSequence.append(cp)
        d.BeamSequence.append(b)
        refs.append(item(ReferencedBeamNumber=num, BeamMeterset=ds_string(total)))
        u = np.r_[0.0, 0.0, np.linspace(0.0, 1.0, n - 4), 1.0, 1.0]
        vals = np.zeros((n, 137, 2), dtype="<f4")
        native_leaf = (
            np.column_stack([np.interp(u, w, axis) for axis in np.column_stack((right, -left)).T])
            / 10
        )
        for k in range(2):
            delta = k * 0.01 * np.sin(9 * u)
            vals[:, 0, k] = (180 - col) % 360
            vals[:, 1, k] = (180 - np.interp(u, w, angle) - delta) % 360
            vals[:, 2:6, k] = np.array([-y[0], y[1], -x[0], x[1]]) / 10
            vals[:, 9, k] = (180 - couch) % 360
            vals[:, 12, k] = u * (total - 0.001 * (k + 1))
            vals[:, 14, k] = u * (count - 1)
            vals[:, 17:, k] = native_leaf + delta[:, None] / 10
        folder = root / "logs" / f"beam_{num:04d}"
        _vostl(folder.with_suffix(".bin"), vals, d.SOPInstanceUID, num)
        _arrays(folder, vals)
    d.FractionGroupSequence = [
        item(
            FractionGroupNumber=1,
            NumberOfBeams=4,
            NumberOfBrachyApplicationSetups=0,
            NumberOfFractionsPlanned=10,
            ReferencedBeamSequence=refs,
        )
    ]
    plan = root / "reference.dcm"
    save_research_dicom(d, plan)
    for fmt in ("bin", "npz"):
        init_case(plan, root / f"{fmt}.json", fmt=fmt)
    return {"synthetic": True, "binary_case": "bin.json", "array_case": "npz.json", "large": large}
