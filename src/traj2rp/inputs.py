"""File boundaries for the observed v5 HD120 layout and explicit case manifests."""

from __future__ import annotations

import io
import json
import os
import struct
from dataclasses import dataclass
from importlib.metadata import version
from pathlib import Path

import numpy as np
import pydicom
from pydicom.errors import InvalidDicomError
from pydicom.uid import UID, RTStructureSetStorage

from .parse_rtplan import indexed, validate_plan
from .parse_trajectory import extract
from .reconstruct_rtplan import digest, load_npz

PROFILE = Path(__file__).parent / "profiles" / "scale3_v5_hd120_joint_experimental.json"
AXIS_IDS = [*range(12), 40, 41, 42, 50]
SAMPLES = [1] * 15 + [122]
SCHEMA = "traj2rp.case.v1"


def json_file(path):
    def unique(pairs):
        row = {}
        for k, v in pairs:
            if k in row:
                raise ValueError("Duplicate JSON key")
            row[k] = v
        return row

    def invalid(_):
        raise ValueError("Non-finite JSON value")

    return json.loads(
        Path(path).read_text(encoding="utf-8-sig"), object_pairs_hook=unique, parse_constant=invalid
    )


def dump(data):
    return json.dumps(data, indent=2, allow_nan=False, sort_keys=True) + "\n"


def read_plan(path):
    try:
        d = pydicom.dcmread(path)
    except InvalidDicomError as exc:
        raise ValueError("Expected a DICOM Part 10 RT Plan file") from exc
    validate_plan(d)
    fm = d.file_meta
    if fm.get("MediaStorageSOPClassUID") != d.SOPClassUID or fm.get(
        "MediaStorageSOPInstanceUID"
    ) != d.get("SOPInstanceUID"):
        raise ValueError("RT Plan file meta does not agree with dataset")
    if (
        d.get("RTPlanGeometry") != "PATIENT"
        or len(d.get("ReferencedStructureSetSequence", [])) != 1
    ):
        raise ValueError("Expected PATIENT geometry with one RTSTRUCT link")
    rs = d.ReferencedStructureSetSequence[0]
    if rs.get("ReferencedSOPClassUID") != RTStructureSetStorage:
        raise ValueError("Reference does not identify RT Structure Set Storage")
    ids = [
        d.get(k)
        for k in ("StudyInstanceUID", "SeriesInstanceUID", "FrameOfReferenceUID", "SOPInstanceUID")
    ]
    ids.append(rs.get("ReferencedSOPInstanceUID"))
    if not all(x and UID(str(x)).is_valid for x in ids) or len(set(ids)) != len(ids):
        raise ValueError("Missing, invalid or reused study, series, frame, plan or RTSTRUCT UID")
    if not d.get("PatientID"):
        raise ValueError("A phantom PatientID is required")
    return d


def reference(path):
    d = read_plan(path)
    if d.get("PlanIntent") not in ("VERIFICATION", "MACHINE_QA", "RESEARCH"):
        raise ValueError("Use a phantom verification, machine QA or research reference plan")
    if str(d.get("RTPlanLabel", "")).startswith(("LOG_E_", "LOG_A_")):
        raise ValueError("Use the original reference plan, not a reconstructed proxy")
    return d


def log_backend():
    try:
        from pylinac import TrajectoryLog
    except (ImportError, OSError, AttributeError) as exc:
        raise ValueError(
            "VOSTL .bin input needs the logs environment. Run traj2rp doctor --logs."
        ) from exc
    if version("pylinac") != "3.51.0" or pydicom.__version__ != "2.4.5":
        raise ValueError("Use the packaged binary-reader pins for pylinac and pydicom")
    return TrajectoryLog


def _binary(path):
    """Bound the declared layout before pylinac allocates its snapshot matrix."""
    with path.open("rb") as f:
        h = f.read(192)
    if (
        len(h) != 192
        or h[:16].rstrip(b"\x00 ") != b"VOSTL"
        or float(h[16:32].rstrip(b"\x00 ")) != 5.0
    ):
        raise ValueError("Expected VOSTL version 5.0")
    size, interval, axes, *rest = struct.unpack_from("<40i", h, 32)
    scale, subbeams, truncated, n, model = rest[-5:]
    if (
        size != 1024
        or interval <= 0
        or axes != 16
        or rest[:16] != AXIS_IDS
        or rest[16:32] != SAMPLES
        or (scale, subbeams, truncated, model) != (3, 1, 0, 3)
        or n < 3
    ):
        raise ValueError("Unsupported, truncated or multi-subbeam VOSTL v5 header")
    # One 560-byte subbeam. Each channel has expected and actual float32 values.
    length = size + 560 + n * sum(SAMPLES) * 8
    if path.stat().st_size not in (length, length + 2):
        raise ValueError("VOSTL byte count disagrees with declared snapshots")
    cls = log_backend()
    try:
        # No filename reaches pylinac, so a neighbouring text file is never consumed.
        with io.BufferedReader(io.BytesIO(path.read_bytes())) as stream:
            trajectory = cls(stream, exclude_beam_off=False)
            arrays, meta = extract(trajectory)
            header = trajectory.header.metadata
            # Only used for cross-beam consistency in memory. Never serialise these identifiers.
            meta["_binary_context"] = (header.patient_id, header.sop_instance_uid)
            return arrays, meta
    except Exception as exc:
        raise ValueError(
            f"pylinac could not decode this VOSTL file ({type(exc).__name__})"
        ) from exc


def read_trajectory(path):
    if path.suffix.lower() == ".bin":
        data, meta = _binary(path)
    elif path.suffix.lower() == ".npz":
        sidecar = path.with_name("summary.json")
        if not sidecar.is_file():
            raise ValueError("Each parser NPZ needs its own sibling summary.json")
        data, meta = load_npz(path), json_file(sidecar)
    else:
        raise ValueError("Use a VOSTL .bin or original parser .npz")
    required = {
        "schema": "dosimetry.trajectory.v1",
        "log_version": 5.0,
        "axis_scale_code": 3,
        "mlc_model_code": 3,
        "mlc_leaf_count": 120,
        "axis_enum": AXIS_IDS,
        "samples_per_axis": SAMPLES,
        "subbeam_count": 1,
        "truncated": False,
    }
    for k, v in required.items():
        if meta.get(k) != v or (k == "truncated" and meta[k] is not False):
            raise ValueError(f"Unexpected or missing trajectory metadata field {k}")
    n = meta.get("snapshot_count")
    dt = meta.get("sampling_interval_ms")
    if (
        type(n) is not int
        or n < 3
        or data["snapshot"].shape != (n,)
        or type(dt) is not int
        or dt <= 0
    ):
        raise ValueError("Invalid snapshot count or sample interval")
    if not np.allclose(data["time_s"], np.arange(n) * dt / 1000.0, rtol=0, atol=1e-8):
        raise ValueError("Time axis disagrees with summary.json")
    for kind in ("expected", "actual"):
        if not np.isin(data["beam_hold_" + kind], [0, 1, 2, 3]).all():
            raise ValueError(f"Unknown {kind} hold code")
        for index, label in [(0, "start"), (-1, "end")]:
            if not np.isclose(
                meta.get(f"{kind}_mu_{label}", np.nan), data["mu_" + kind][index], rtol=0, atol=1e-7
            ):
                raise ValueError(f"{kind} MU {label} differs from parser metadata")
    return data, meta


@dataclass(frozen=True)
class Case:
    path: Path | None  # Directory conversion assigns the logs in memory.
    plan: Path
    group: int
    logs: dict[int, Path]

    def fingerprints(self):
        result = {"reference": digest(self.plan), "mapping": digest(PROFILE)}
        if self.path is not None:
            result["case"] = digest(self.path)
        for number, path in self.logs.items():
            result[f"beam_{number}"] = digest(path)
            if path.suffix.lower() == ".npz":
                result[f"metadata_{number}"] = digest(path.with_name("summary.json"))
        return result


def parse_case(path):
    """Paths in the file are relative to its folder, even when invoked elsewhere."""
    path = Path(path).resolve(strict=True)
    job = json_file(path)
    if (
        not isinstance(job, dict)
        or job.get("schema") != SCHEMA
        or set(job) != {"schema", "reference_plan", "fraction_group_number", "beams"}
    ):
        raise ValueError("Expected traj2rp.case.v1. Use init to create a new case.")
    fg = job["fraction_group_number"]
    if type(fg) is not int or fg < 1:
        raise ValueError("Invalid fraction group number")

    def resolve(name):
        if not isinstance(name, str) or not name.strip():
            raise ValueError("Empty or invalid input path")
        return (path.parent / Path(name).expanduser()).resolve()

    logs = {}
    sidecars = set()
    for row in job["beams"]:
        if set(row) != {"beam_number", "trajectory"}:
            raise ValueError("Each beam needs beam_number and trajectory")
        n = row["beam_number"]
        if type(n) is not int or n < 1 or n in logs:
            raise ValueError("Invalid or duplicate beam number")
        p = resolve(row["trajectory"])
        if p in logs.values():
            raise ValueError("Duplicate log path")
        if p.suffix.lower() not in (".npz", ".bin"):
            raise ValueError(f"Beam {n} needs .bin or .npz")
        if not p.is_file():
            raise ValueError(f"Beam {n} input missing. Check path relative to case file.")
        if p.suffix.lower() == ".npz":
            sidecar = p.with_name("summary.json")
            if sidecar in sidecars or not sidecar.is_file():
                raise ValueError(f"Beam {n} needs its own sibling summary.json")
            sidecars.add(sidecar)
        logs[n] = p
    if len(logs) < 2:
        raise ValueError("Joint mapping requires at least two beams")
    return Case(path, resolve(job["reference_plan"]), fg, logs)


def select_group(d, group=None):
    _, groups = validate_plan(d)
    if group is None and len(groups) == 1:
        group = next(iter(groups))
    if group not in groups or group < 1:
        raise ValueError(f"Select a fraction group with --group from {sorted(groups)}")
    beams = indexed(groups[group].ReferencedBeamSequence, "ReferencedBeamNumber")
    if len(beams) < 2:
        raise ValueError("Joint mapping requires at least two beams")
    if min(beams) < 1:
        raise ValueError("Expected positive beam numbers")
    return group, beams


def init_case(plan, out, group=None, fmt="bin"):
    plan, out = Path(plan).resolve(strict=True), Path(out).absolute()
    group, beams = select_group(reference(plan), group)
    try:
        rel = Path(os.path.relpath(plan, out.parent)).as_posix()
    except ValueError:
        rel = plan.as_posix()  # Windows volumes can differ.

    def location(n):
        stem = f"logs/beam_{n:04d}"
        return stem + ".bin" if fmt == "bin" else stem + "/trajectory.npz"

    case = {
        "schema": SCHEMA,
        "fraction_group_number": int(group),
        "reference_plan": rel,
        "beams": [{"beam_number": n, "trajectory": location(n)} for n in beams],
    }
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("x", encoding="utf-8") as f:
        f.write(dump(case))
    return {
        "beams": list(beams),
        "group": int(group),
        "format": fmt,
        "action": "Check each BeamNumber and edit the log paths before preview.",
    }
