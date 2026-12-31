"""Shared reconstruction, review and numeric DICOM readback for either input route."""

from __future__ import annotations

import math
import os
import platform
from contextlib import contextmanager
from dataclasses import dataclass
from importlib.metadata import version
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pydicom

from . import __version__
from .association import require_arc, validate_context
from .coordinate_transform import read_profile
from .dose_references import reference_metadata
from .inputs import PROFILE, Case, dump, json_file, parse_case, read_plan, reference
from .parse_rtplan import validate_plan
from .reconstruct_full_plan import compose_full, prepare_full
from .reconstruct_rtplan import digest, save_research_dicom
from .reconstruct_tps_proxy import proxy_beam
from .validate_full_rtplan import validate_full


@contextmanager
def publication(destination):
    """Publish a complete result on the same volume. Never reuse an output folder."""
    out = Path(destination).absolute()
    if os.path.lexists(out):
        raise ValueError("Output exists. Choose a new output directory.")
    out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".traj2rp-", dir=out.parent) as tmp:
        stage = Path(tmp) / "results"
        stage.mkdir(mode=0o700)
        yield stage
        if os.path.lexists(out):
            raise ValueError("Output appeared during processing. No overwrite.")
        stage.rename(out)


def environment(binary=False):
    info = {
        "traj2rp": __version__,
        "python": platform.python_version(),
        "numpy": np.__version__,
        "pydicom": pydicom.__version__,
    }
    if binary:
        info["pylinac"] = version("pylinac")
    return info


@dataclass
class Run:
    case: Case
    source: pydicom.dataset.Dataset
    order: list
    plans: dict
    metadata: dict
    raw: dict
    selected: dict
    full: dict
    review: dict
    preserve_dose_references: bool

    def unchanged(self):
        if self.case.fingerprints() != self.review["sha256"]:
            raise ValueError("Inputs changed during the run")

    def validate(self, rp, *, baseline=False):
        kind, grid = self.review["kind"], self.review["grid"]
        validate_context(rp, self.source, kind, grid)
        return validate_full(
            rp,
            self.selected,
            kind,
            self.case.group,
            self.source,
            preserve_dose_references=None if baseline else self.preserve_dose_references,
        )

    def write_review(self, stage):
        """Keep the toolkit v1 map format usable by the original offline tools."""
        hashes = {}
        for n in self.order:
            for key, table in [("full", self.raw), ("proxy", self.selected)]:
                if key == "proxy" and self.review["grid"] == "full":
                    continue
                path = stage / key / f"beam_{n:04d}" / "mapped_trajectory.npz"
                path.parent.mkdir(parents=True)
                np.savez_compressed(path, **table[n])
                hashes[path.relative_to(stage).as_posix()] = digest(path)
                if key == "full":
                    self.full["beams"][str(n)]["mapped_trajectory_sha256"] = digest(path)
        summary = stage / "full" / "full_reconstruction_summary.json"
        summary.write_text(dump(self.full), encoding="utf-8")
        hashes[summary.relative_to(stage).as_posix()] = digest(summary)
        (stage / "review.json").write_text(
            dump({**self.review, "artifacts": hashes}), encoding="utf-8"
        )

    def write_rp(self, stage, *, used_uids=None):
        kind, grid = self.review["kind"], self.review["grid"]
        ds = compose_full(
            self.source,
            self.case.group,
            self.order,
            self.plans,
            self.metadata,
            self.selected,
            kind,
            preserve_dose_references=self.preserve_dose_references,
        )
        if grid == "proxy":
            ds.RTPlanLabel = f"LOG_{kind[0].upper()}_TPS_PROXY"
            ds.RTPlanName = f"Experimental {kind} original CP grid proxy"
            ds.RTPlanDescription = (
                "UNVALIDATED RESEARCH PROXY ONLY. NOT FOR DELIVERY OR CLINICAL DECISIONS."
            )
            ds.SeriesDescription = "EXPERIMENTAL TPS RESEARCH PROXY - NOT FOR TREATMENT"
            ds.SeriesNumber = 903 if kind == "actual" else 904
            name = f"RP_RESEARCH_TPS_PROXY_{kind}.dcm"
        else:
            name = f"RP_RESEARCH_FULL_{kind}.dcm"
        dest = stage / name
        save_research_dicom(ds, dest)
        del ds
        written = read_plan(dest)
        check = self.validate(written)
        if check["dose_references"] != self.review["dose_references"]:
            raise ValueError("Dose reference metadata differs from review")
        if used_uids is not None:
            ids = {written.SOPInstanceUID, written.SeriesInstanceUID}
            if used_uids.intersection(ids):
                raise ValueError("Paired RPs must have distinct series and instance UIDs")
            used_uids.update(ids)
        self.unchanged()
        return {"output": name, "output_sha256": digest(dest), "roundtrip": check}


def build(case_path, kind="expected", grid="proxy", *, preserve_dose_references=True):
    """Compute one explicitly selected channel, retaining both full-resolution channels."""
    return build_channels(
        parse_case(case_path), (kind,), grid, preserve_dose_references=preserve_dose_references
    )[kind]


def build_channels(case, kinds, grid="proxy", *, preserve_dose_references=True):
    """Run the full joint fit once so both channels share exactly the same inputs."""
    if not set(kinds) <= {"expected", "actual"} or grid not in ("proxy", "full"):
        raise ValueError("Invalid channel or grid")
    hashes = case.fingerprints()
    source = reference(case.plan)
    refs = reference_metadata(source, case.group, preserve_dose_references)
    profile = read_profile(PROFILE)
    prepared = prepare_full(source, case.group, case.logs, profile)
    return {
        kind: _select_channel(
            case,
            hashes,
            source,
            profile,
            prepared,
            kind,
            grid,
            refs.summary(preserve_dose_references),
        )
        for kind in kinds
    }


def _select_channel(case, hashes, source, profile, prepared, kind, grid, reference_summary):
    order, plans, meta, raw, reports, _, joint = prepared
    fractions = int(validate_plan(source)[1][case.group].NumberOfFractionsPlanned)
    if fractions < 1:
        raise ValueError("Reference fraction count must be positive")
    selected, by_number = {}, {}
    for n in order:
        require_arc(source, n, case.group, plans[n], meta[n])
        r = reports[n]
        stats = r["mu"][kind]
        row = {
            "snapshots": r["source_snapshot_count"],
            "reference_cp": r["planned_control_points"],
            "planned_mu": r["planned_mu"],
            "expected_mu": r["mu"]["expected"]["total"],
            "actual_mu": r["mu"]["actual"]["total"],
            "selected_mu": stats["total"],
            "positive_mu_touching_nonzero_hold": stats["positive_mu_touching_nonzero_hold"],
            "expected_match": r["expected_match"],
            "sampling_interval_ms": r["sampling_interval_ms"],
            "geometry": r["geometry"][kind],
        }
        if grid == "proxy":
            try:
                selected[n], row["proxy"] = proxy_beam(plans[n], raw[n], kind)
            except ValueError as exc:
                raise ValueError(f"Beam {n}: {exc}") from exc
        else:
            selected[n] = raw[n]
        leaves = selected[n]["device_MLCX_positions_mm_" + kind]
        gaps = leaves[:, 60:] - leaves[:, :60]
        row["output_geometry"] = {
            "negative_leaf_gap_count": int(np.count_nonzero(gaps < 0)),
            "minimum_leaf_gap_mm": float(gaps.min()),
        }
        row["output_cp"] = len(selected[n]["snapshot"])
        by_number[str(n)] = row

    def total(key):
        return math.fsum(v[key] for v in by_number.values())

    def count(key):
        return sum(v[key] for v in by_number.values())

    hold = total("positive_mu_touching_nonzero_hold")
    findings = []
    for number, row in by_number.items():
        if row["positive_mu_touching_nonzero_hold"] > 0:
            findings.append(f"Beam {number}: positive MU touches a nonzero hold endpoint.")
        if (
            row["geometry"]["negative_leaf_gap_count"]
            or row["output_geometry"]["negative_leaf_gap_count"]
        ):
            findings.append(
                f"Beam {number}: negative MLC gaps in mapped or selected data. Check geometry before use."
            )
        if row.get("proxy", {}).get("raw_opposite_direction_positive_mu", 0) > 0:
            findings.append(
                f"Beam {number}: local gantry reversal with positive MU approximated on the proxy grid."
            )
    agg = {
        k: {
            "total": total(k + "_mu"),
            "zero_intervals": sum(r["mu"][k]["zero_intervals"] for r in reports.values()),
            "positive_mu_touching_nonzero_hold": math.fsum(
                r["mu"][k]["positive_mu_touching_nonzero_hold"] for r in reports.values()
            ),
        }
        for k in ("expected", "actual")
    }
    full = {
        "schema": "dosimetry.full_plan_reconstruction.v1",
        "clinical_use": False,
        "coordinate_mapping_verified": False,
        "dicom_written": False,
        "mapped_hashes_required": True,
        "profile": profile,
        "fraction_group_number": case.group,
        "original_fractions_planned": fractions,
        "reconstructed_fractions": 1,
        "kind": kind,
        "beam_order": order,
        "beam_count": len(order),
        "total_snapshots": count("snapshots"),
        "planned_total_mu": total("planned_mu"),
        "mu": agg,
        "beams": {str(n): reports[n] for n in order},
        "joint_best_candidates": joint["best_candidates"],
        "input_sha256": {
            "source_plan": hashes["reference"],
            "profile": hashes["mapping"],
            **({"manifest": hashes["case"]} if "case" in hashes else {}),
        },
    }
    binary = any(p.suffix.lower() == ".bin" for p in case.logs.values())
    review = {
        "schema": "traj2rp.review.v1",
        "versions": environment(binary),
        "sha256": hashes,
        "kind": kind,
        "grid": grid,
        "clinical_use": False,
        "dicom_written": False,
        "coordinate_mapping_verified": False,
        "provincial_mc_tested": False,
        "dose_calculated": False,
        "dose_references": reference_summary,
        "profile": profile["name"],
        "fraction_group": case.group,
        "reference_fractions": fractions,
        "reconstructed_fractions": 1,
        "reference_mu_per_fraction": total("planned_mu"),
        "selected_mu": total("selected_mu"),
        "snapshots": count("snapshots"),
        "reference_cp": count("reference_cp"),
        "output_cp": count("output_cp"),
        "positive_mu_touching_nonzero_hold": hold,
        "hold_acknowledgement_required": hold > 0,
        "findings": findings,
        "beams": by_number,
        "sampling": "Original normalized MU grid, interpolated"
        if grid == "proxy"
        else "One CP per snapshot, including zero MU",
        "static_geometry": "Original plan isocentre, collimator, couch and table. No log-to-patient translation.",
        "scope": "Offline phantom research only. No dose calculation, physical validation or treatment delivery.",
    }
    result = Run(
        case,
        source,
        order,
        plans,
        meta,
        raw,
        selected,
        full,
        review,
        reference_summary["mode"] == "metadata",
    )
    result.unchanged()
    return result


def preview(
    case_path, out, *, kind="expected", grid="proxy", baseline=None, preserve_dose_references=True
):
    """Replay is a read-only comparison to an already associated research RP."""
    with publication(out) as stage:
        r = build(case_path, kind, grid, preserve_dose_references=preserve_dose_references)
        if baseline is not None:
            before = digest(baseline)
            verification = r.validate(read_plan(baseline), baseline=True)
            if digest(baseline) != before:
                raise ValueError("Baseline changed during replay")
            result = {
                "schema": "traj2rp.replay.v1",
                "baseline_sha256": before,
                "clinical_use": False,
                "provincial_mc_tested": False,
                "comparison": verification,
            }
            (stage / "replay.json").write_text(dump(result), encoding="utf-8")
        r.write_review(stage)
        r.unchanged()
    return r.review


def export(
    case_path,
    review_dir,
    out,
    *,
    confirm_phantom=False,
    accept_mapping=False,
    acknowledge_hold=False,
):
    """Recompute from original inputs. Never trust a mutable preview as source geometry."""
    if not confirm_phantom or not accept_mapping:
        raise ValueError("Export requires --confirm-phantom and --accept-experimental-mapping")
    root = Path(review_dir)
    path = root / "review.json"
    checksum = digest(path)
    saved = json_file(path)
    if saved["schema"] != "traj2rp.review.v1":
        raise ValueError("Unknown preview format")
    artifacts = saved.pop("artifacts")
    with publication(out) as stage:
        mode = saved.get("dose_references", {}).get("mode")
        if mode not in ("metadata", "omit"):
            raise ValueError("Missing or invalid dose reference mode. Make a fresh preview.")
        r = build(
            case_path, saved["kind"], saved["grid"], preserve_dose_references=mode == "metadata"
        )
        if dump(saved) != dump(r.review):
            raise ValueError(
                "Review, inputs, environment or diagnostics changed. Make a fresh preview."
            )
        expected = {"full/full_reconstruction_summary.json"}
        for n in r.order:
            for key in ("full", "proxy") if saved["grid"] == "proxy" else ("full",):
                expected.add(f"{key}/beam_{n:04d}/mapped_trajectory.npz")
        if set(artifacts) != expected or any(digest(root / k) != artifacts[k] for k in expected):
            raise ValueError("Reviewed artifacts changed. Make a fresh preview.")
        if r.review["hold_acknowledgement_required"] and not acknowledge_hold:
            raise ValueError(
                "Positive MU adjoins a nonzero hold. Review the affected beam(s) before --acknowledge-hold."
            )
        written = r.write_rp(stage)
        if checksum != digest(path):
            raise ValueError("Review changed during export")
        result = {
            **saved,
            **written,
            "schema": "traj2rp.export.v1",
            "review_sha256": checksum,
            "dicom_written": True,
            "approval_status": "UNAPPROVED",
            "plan_intent": "RESEARCH",
            "phantom_confirmed": True,
            "experimental_mapping_accepted": True,
            "hold_acknowledged": bool(acknowledge_hold),
        }
        (stage / "export.json").write_text(dump(result), encoding="utf-8")
    return result
