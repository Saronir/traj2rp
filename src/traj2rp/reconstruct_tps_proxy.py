"""Build an approximate original-CP-grid, offline phantom TPS research proxy.

Does not modify the original source, mapped trajectories or existing DICOM files.
No clinical use, treatment delivery, or clinical TPS import.
"""

from __future__ import annotations

import numpy as np

from .compare_plan_log import checked, interp, metrics
from .coordinate_transform import circular_delta, device_keys
from .reconstruct_rtplan import rotation_directions


def brackets(mu, target):
    """Select last zero-MU and first final-MU samples; require unique interior targets."""
    left, right, frac = [], [], []
    for i, t in enumerate(target):
        lo, hi = int(np.searchsorted(mu, t, "left")), int(np.searchsorted(mu, t, "right"))
        if i == 0:
            left_idx = right_idx = hi - 1
        elif i == len(target) - 1:
            left_idx = right_idx = lo
        elif hi > lo:
            if hi - lo != 1:
                raise ValueError(f"Ambiguous interior MU plateau at target {t:.12g}")
            left_idx = right_idx = lo
        else:
            left_idx, right_idx = lo - 1, lo
        if left_idx < 0 or right_idx >= len(mu):
            raise ValueError("Target outside source MU range")
        left.append(left_idx)
        right.append(right_idx)
        frac.append(
            0.0 if left_idx == right_idx else (t - mu[left_idx]) / (mu[right_idx] - mu[left_idx])
        )
    return np.asarray(left), np.asarray(right), np.asarray(frac)


def proxy_beam(plan, mapped, kind):
    """Resample via MU, retaining no pre-/post-irradiation duplicates in output.

    A nonmonotonic proxy is rejected, never forced to move in a particular direction.
    Residuals use all irradiating interval endpoints, including both sides of holds.
    """
    u = checked(plan, "normalized_meterset").copy()
    if u.ndim != 1 or len(u) < 2 or u[0] != 0 or u[-1] != 1 or np.any(np.diff(u) <= 0):
        raise ValueError("TPS proxy requires strictly increasing original CP weights from 0 to 1")
    source_dirs = np.asarray(plan["gantry_direction"])
    direction = source_dirs[0]
    if (
        direction not in ("CW", "CC")
        or np.any(source_dirs[:-1] != direction)
        or source_dirs[-1] != "NONE"
    ):
        raise ValueError("TPS proxy requires an original single-direction arc")
    _, sd = rotation_directions(plan["gantry_deg"], 1)
    if not np.array_equal(sd, source_dirs):
        raise ValueError("Original CP angles do not encode a single short-step arc")

    mu = checked(mapped, "cumulative_mu_" + kind)
    if mu.ndim != 1 or len(mu) < 3 or mu[0] != 0 or mu[-1] <= 0 or np.any(np.diff(mu) < 0):
        raise ValueError("Invalid mapped cumulative MU")
    n = len(mu)
    if not np.array_equal(mapped["snapshot"], np.arange(n)):
        raise ValueError("Missing or inconsistent mapped snapshot indices")
    target = u * mu[-1]
    if np.any(np.diff(target) <= 0):
        raise ValueError("Collapsed proxy MU interval")
    left_idx, right_idx, f = brackets(mu, target)
    axes = ["gantry_deg", "collimator_deg", "couch_rotation_deg", *device_keys(plan).values()]
    proxy = {
        "snapshot": np.arange(len(u)),
        "cumulative_mu_" + kind: target,
        "device_MLCX_boundaries_mm": np.asarray(mapped["device_MLCX_boundaries_mm"]).copy(),
    }
    if not np.array_equal(proxy["device_MLCX_boundaries_mm"], plan["device_MLCX_boundaries_mm"]):
        raise ValueError("Source and mapped MLC boundaries differ")
    active = np.diff(mu) > 0
    endpoints = np.r_[active, False] | np.r_[False, active]
    q = mu[endpoints]
    # Reinterpolate proxy at original dose-bearing interval endpoints for a geometry
    # residual (not a fluence/dose metric; interpolation between CPs is an assumption).
    audit = {}
    against_original = {}
    for axis in axes:
        k = axis + "_" + kind
        angular = axis.endswith("_deg")
        raw = checked(mapped, k)
        if raw.shape != (n, *np.asarray(plan[axis]).shape[1:]):
            raise ValueError(f"Shape mismatch: {k}")
        v = interp(raw, left_idx, right_idx, f, angle=angular)
        proxy[k] = v
        if angular:
            unwrapped = np.r_[v[0], v[0] + np.cumsum(circular_delta(v[1:], v[:-1]))]
            predicted = np.interp(q, target, unwrapped) % 360.0
        else:
            predicted = np.column_stack([np.interp(q, target, col) for col in v.T])
        audit[axis] = metrics(predicted, raw[endpoints], angular)
        against_original[axis] = metrics(v, np.asarray(plan[axis]), angular)
    # Check serialized angles, not just the in-memory interpolants. Identical
    # angles with CW/CC would denote full turns, not a stopped gantry.
    _, dirs = rotation_directions(proxy["gantry_deg_" + kind], 1)
    if np.any(dirs[:-1] != direction) or dirs[-1] != "NONE":
        bad = np.flatnonzero(dirs[:-1] != direction)
        raise ValueError(
            f"Proxy contains stationary/opposite gantry intervals at CPs {bad[:12].tolist()}; not forcing rotation"
        )
    raw_a = checked(mapped, "gantry_deg_" + kind, (n,))
    raw_d = circular_delta(raw_a[1:], raw_a[:-1])
    sign = 1 if direction == "CW" else -1
    opposing = raw_d * sign < 0
    hold = checked(mapped, "beam_hold_" + kind, (n,)) != 0
    positive_hold = float(np.diff(mu)[hold[:-1] | hold[1:]].sum())
    report = {
        "kind": kind,
        "raw_snapshot_count": n,
        "proxy_control_points": len(u),
        "arc_direction": str(direction),
        "total_mu": float(mu[-1]),
        "start_raw_index": int(left_idx[0]),
        "end_raw_index": int(left_idx[-1]),
        "leading_zero_mu_intervals_excluded": int(left_idx[0]),
        "trailing_zero_mu_intervals_excluded": int(n - 1 - left_idx[-1]),
        "interior_zero_mu_intervals_excluded": int(
            np.sum(np.diff(mu)[left_idx[0] : left_idx[-1]] == 0)
        ),
        "raw_opposite_direction_intervals": int(np.sum(opposing)),
        "raw_opposite_direction_positive_mu_intervals": int(np.sum(opposing & active)),
        "raw_opposite_direction_positive_mu": float(np.diff(mu)[opposing & active].sum()),
        "raw_positive_mu_touching_nonzero_hold": positive_hold,
        "proxy_vs_raw_irradiating_endpoint_residuals": audit,
        "proxy_vs_original_plan_cp_residuals": against_original,
    }
    return proxy, report
