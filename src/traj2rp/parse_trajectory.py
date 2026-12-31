"""Trajectory log export for research; not clinical QA or delivered dose."""

from __future__ import annotations

import math

import numpy as np

SCHEMA = "dosimetry.trajectory.v1"
MU_EPS = 1e-6

# Convert documented pylinac centimetres to millimetres. Do not reinterpret signs,
# bank numbering, reference planes, or machine/modified-IEC coordinate scales.
REQUIRED = (
    ("gantry_deg", "gantry", 1),
    ("collimator_deg", "collimator", 1),
    ("jaw_x1_mm", "jaws.x1", 10),
    ("jaw_x2_mm", "jaws.x2", 10),
    ("jaw_y1_mm", "jaws.y1", 10),
    ("jaw_y2_mm", "jaws.y2", 10),
    ("mu", "mu", 1),
    ("beam_hold", "beam_hold", 1),
    ("control_point", "control_point", 1),
    ("carriage_a_mm", "carriage_A", 10),
    ("carriage_b_mm", "carriage_B", 10),
    ("couch_vertical_mm", "couch.vert", 10),
    ("couch_longitudinal_mm", "couch.long", 10),
    ("couch_lateral_mm", "couch.latl", 10),
    ("couch_rotation_deg", "couch.rotn", 1),
)
OPTIONAL = (
    ("couch_pitch_deg", "couch.pitch", 1),
    ("couch_roll_deg", "couch.roll", 1),
)
CIRCULAR = {"gantry_deg", "collimator_deg", "couch_rotation_deg"}


def dotted(obj, name):
    for part in name.split("."):
        obj = getattr(obj, part, None)
        if obj is None:
            return None
    return obj


def checked_vector(value, n, name):
    a = np.asarray(value, dtype=np.float64)
    if a.shape != (n,):
        raise ValueError(f"{name}: expected {n} snapshots, got {a.shape}")
    if not np.isfinite(a).all():
        raise ValueError(f"{name}: nonfinite sample")
    return a


def sample_axis(obj, n, name, multiplier):
    return tuple(
        checked_vector(getattr(obj, kind), n, f"{name}.{kind}") * multiplier
        for kind in ("actual", "expected")
    )


def angular_error(actual, expected):
    return (actual - expected + 180.0) % 360.0 - 180.0


def delta_mu(mu):
    """Signed difference from preceding sample; first interval is unobserved."""
    return np.r_[np.nan, np.diff(mu)]


def extract(log):
    """Convert a pylinac TrajectoryLog to numeric arrays and a metadata dict."""
    h = log.header
    ad = log.axis_data
    n = int(h.num_snapshots)
    dt_ms = int(h.sampling_interval)
    if str(h.header).strip("\x00 ") != "VOSTL":
        raise ValueError("Not a Varian trajectory log")
    if n < 1 or dt_ms <= 0:
        raise ValueError("Invalid snapshot count or sampling interval")

    arrays = {
        "snapshot": np.arange(n, dtype=np.int64),
        "time_s": np.arange(n, dtype=np.float64) * dt_ms / 1000.0,
    }
    scalar_names = []
    for name, attr, factor in REQUIRED + OPTIONAL:
        axis = dotted(ad, attr)
        if axis is None:
            if (name, attr, factor) in OPTIONAL:
                continue
            raise ValueError(f"Required pylinac axis missing: {attr}")
        actual, expected = sample_axis(axis, n, name, factor)
        arrays[name + "_actual"] = actual
        arrays[name + "_expected"] = expected
        arrays[name + "_error"] = (
            angular_error(actual, expected) if name in CIRCULAR else actual - expected
        )
        scalar_names.append(name)

    leaves = ad.mlc.leaf_axes
    ids = sorted(leaves)
    if ids != list(range(1, int(h.num_mlc_leaves) + 1)) or not ids:
        raise ValueError("Leaf axes inconsistent with header leaf count")
    if len(ids) % 2:
        raise ValueError("Odd number of MLC leaves")
    actual, expected = zip(*(sample_axis(leaves[i], n, f"leaf {i}", 10) for i in ids))
    arrays["leaf_ids"] = np.asarray(ids, dtype=np.int32)
    arrays["mlc_actual_mm"] = np.stack(actual, axis=1)
    arrays["mlc_expected_mm"] = np.stack(expected, axis=1)
    arrays["mlc_error_mm"] = arrays["mlc_actual_mm"] - arrays["mlc_expected_mm"]

    actual_mu = arrays["mu_actual"]
    expected_mu = arrays["mu_expected"]
    arrays["delta_mu_actual"] = da = delta_mu(actual_mu)
    arrays["delta_mu_expected"] = de = delta_mu(expected_mu)
    arrays["positive_mu_interval"] = da > MU_EPS
    arrays["mu_decrease_interval"] = da < -MU_EPS
    hold = arrays["beam_hold_actual"]
    # This is the documented automatic hold state, not a beam-current detector.
    arrays["hold_state_normal"] = hold == 0
    arrays["hold_state_at_interval_either_end"] = np.r_[False, (hold[:-1] != 0) | (hold[1:] != 0)]
    arrays["positive_mu_with_nonzero_hold_endpoint"] = (
        arrays["positive_mu_interval"] & arrays["hold_state_at_interval_either_end"]
    )

    # Explicit allow-list: no patient/plan/beam names, UIDs or original paths.
    scale = int(h.axis_scale)
    mlc_model = int(h.mlc_model)
    truncated = bool(h.is_truncated)
    counts = {str(float(k)): int(v) for k, v in zip(*np.unique(hold, return_counts=True))}
    warnings = []
    if truncated:
        warnings.append("Header indicates truncation; data represent a partial log.")
    if scale not in (1, 2, 3):
        warnings.append("Unknown axis scale; no coordinate transformation attempted.")
    if not np.isin(hold, [0, 1, 2, 3]).all():
        warnings.append("Unknown actual beam-hold code(s).")
    if np.any(da < -MU_EPS) or np.any(de < -MU_EPS):
        warnings.append(
            "Cumulative MU decreases; signed intervals retained; weighted diagnostics may be unavailable."
        )
    if abs(actual_mu[0]) > MU_EPS or abs(expected_mu[0]) > MU_EPS:
        warnings.append(
            "First MU sample is nonzero; pre-first-sample delivery is not reconstructed."
        )

    subbeams = []
    for sb in getattr(getattr(log, "subbeams", None), "subbeams", []):
        item = {}
        for name in ("control_point", "sequence_num", "mu_delivered", "rad_time"):
            v = getattr(sb, name, None)
            if isinstance(v, (int, float, np.integer, np.floating)) and math.isfinite(float(v)):
                item[name] = float(v)
        subbeams.append(item)

    meta = {
        "schema": SCHEMA,
        "log_version": float(h.version),
        "snapshot_count": n,
        "sampling_interval_ms": dt_ms,
        "recorded_sample_span_s": float(arrays["time_s"][-1]),
        "axis_scale_code": scale,
        "axis_scale_description": {
            1: "machine scale",
            2: "modified IEC 61217",
            3: "experimental scale 3",
        }.get(scale, "unknown"),
        "mlc_model_code": mlc_model,
        "mlc_model_description": {2: "NDS 120 (e.g. Millennium)", 3: "NDS 120 HD"}.get(
            mlc_model, "unknown"
        ),
        "mlc_leaf_count": len(ids),
        "mlc_array_order": "snapshot, ascending original 1-based pylinac leaf ID",
        "subbeam_count": int(h.num_subbeams),
        "subbeams": subbeams,
        "truncated": truncated,
        "axis_enum": np.asarray(h.axis_enum).astype(int).tolist(),
        "samples_per_axis": np.asarray(h.samples_per_axis).astype(int).tolist(),
        "scalar_axes": scalar_names,
        "actual_mu_start": float(actual_mu[0]),
        "actual_mu_end": float(actual_mu[-1]),
        "expected_mu_start": float(expected_mu[0]),
        "expected_mu_end": float(expected_mu[-1]),
        "observed_actual_mu_change": float(actual_mu[-1] - actual_mu[0]),
        "observed_expected_mu_change": float(expected_mu[-1] - expected_mu[0]),
        "sum_positive_actual_mu_intervals": float(np.nansum(da[da > MU_EPS])),
        "negative_actual_mu_intervals": int(np.sum(da < -MU_EPS)),
        "negative_expected_mu_intervals": int(np.sum(de < -MU_EPS)),
        "positive_actual_mu_intervals": int(np.sum(da > MU_EPS)),
        "positive_mu_with_nonzero_hold_endpoint": int(
            np.sum(arrays["positive_mu_with_nonzero_hold_endpoint"])
        ),
        "sum_positive_mu_with_nonzero_hold_endpoint": float(
            np.sum(da[arrays["positive_mu_with_nonzero_hold_endpoint"]])
        ),
        "sum_positive_mu_at_nonzero_hold_current_sample": float(
            np.sum(da[(da > MU_EPS) & (hold != 0)])
        ),
        "actual_hold_code_counts": counts,
        "warnings": warnings,
        "notes": [
            "Actual means log-recorded, expected means log-expected, not independently measured or RTPLAN-verified.",
            "All recorded snapshots preserved. Nominal sample time is not complete wall-clock treatment time; manual pauses may be absent.",
            "Length axes converted from cm to mm; angular axes in degrees; original machine sign and axis-scale conventions retained.",
            "delta_mu is signed snapshot-to-snapshot change; first row is NaN (no preceding sample). No hold filtering or reset repair.",
            "Small positive MU changes with nonzero hold codes may reflect readout increments or state-transition sampling. They are flagged but not presumed to be radiation delivered during a hold.",
            "Hold and control-point codes are categorical/index-like; numerical differences are not physical position errors.",
            "No patient or plan identifiers intentionally exported. Review outputs and inputs under institutional data governance.",
            "Research only. No clinical dose, delivery certification, or pass/fail threshold.",
        ],
    }
    return arrays, meta
