"""Combine candidate scores across explicitly matched, independent beam diagnostics."""

from __future__ import annotations

import json
import math

AXES = ("gantry_deg", "collimator_deg", "couch_rotation_deg", "X", "Y", "MLCX")
COUNTS = dict(gantry_deg=8, collimator_deg=8, couch_rotation_deg=8, X=8, Y=8, MLCX=16)


def candidate_id(mapping):
    return json.dumps(mapping, sort_keys=True, separators=(",", ":"))


def combine(reports):
    if len(reports) < 2:
        raise ValueError("At least two distinct beam reports required")
    first = reports[0]
    beam_numbers = set()
    for r in reports:
        if r.get("schema") != "dosimetry.plan_log_mapping_diagnostic.v1":
            raise ValueError("Expected mapping_summary.json from compare_plan_log.py")
        for k in (
            "log_version",
            "log_axis_scale_code",
            "plan_fraction_group_number",
            "alignment_mode",
        ):
            if r.get(k) != first.get(k):
                raise ValueError(f"Inconsistent report field {k}")
        b = r["plan_beam_number"]
        if b in beam_numbers:
            raise ValueError(f"Duplicate mapping report for beam {b}")
        beam_numbers.add(b)
        if set(r["candidate_rankings"]) != set(AXES):
            raise ValueError(f"Beam {b}: all six axes required")
        if r["matched_control_points"] < 3:
            raise ValueError(f"Beam {b}: too few matches")
    out = {
        "schema": "dosimetry.joint_mapping_diagnostic.v1",
        "coordinate_mapping_verified": False,
        "beam_numbers": sorted(beam_numbers),
        "fraction_group_number": first["plan_fraction_group_number"],
        "log_version": first["log_version"],
        "log_axis_scale_code": first["log_axis_scale_code"],
        "rankings": {},
        "best_candidates": {},
        "policy": "Pooled RMS = sqrt(sum(n*rms^2)/sum(n)); same candidate evaluated on every beam. Joint fit is not physical verification.",
    }
    for axis in AXES:
        units = "deg" if axis.endswith("_deg") else "mm"
        merged = {}
        full_set = None
        for r in reports:
            b = r["plan_beam_number"]
            ids = set()
            rows = r["candidate_rankings"][axis]
            if len(rows) != COUNTS[axis]:
                raise ValueError(f"Beam {b}: incomplete candidate enumeration for {axis}")
            n_expected = r["matched_control_points"] * (
                120 if axis == "MLCX" else 2 if axis in ("X", "Y") else 1
            )
            for row in rows:
                k = candidate_id(row["mapping"])
                if k in ids:
                    raise ValueError(f"Duplicate candidate for {axis} beam {b}")
                ids.add(k)
                rms, n = float(row["rms"]), row["compared_values"]
                if row["units"] != units or not math.isfinite(rms) or rms < 0 or n != n_expected:
                    raise ValueError(f"Invalid score/count for {axis}, beam {b}")
                v = merged.setdefault(
                    k, dict(mapping=row["mapping"], squared_sum=0.0, compared_values=0, beam_rms={})
                )
                v["squared_sum"] += rms * rms * n
                v["compared_values"] += n
                v["beam_rms"][str(b)] = rms
            if full_set is None:
                full_set = ids
            elif ids != full_set:
                raise ValueError(f"Candidate sets differ for {axis}")
        ranked = []
        for v in merged.values():
            v["rms"] = math.sqrt(v.pop("squared_sum") / v["compared_values"])
            v["units"] = units
            ranked.append(v)
        ranked.sort(key=lambda v: v["rms"])
        best, second = ranked[:2]
        gap = second["rms"] - best["rms"]
        out["rankings"][axis] = ranked
        out["best_candidates"][axis] = dict(
            best=best,
            runner_up=second,
            rms_gap=gap,
            distinct_winner=not math.isclose(
                best["rms"], second["rms"], rel_tol=1e-7, abs_tol=1e-8
            ),
        )
    return out
