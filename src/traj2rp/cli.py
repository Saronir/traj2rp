"""Command line for offline, nonclinical phantom workflows."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from zipfile import BadZipFile

from . import __version__


def parser():
    p = argparse.ArgumentParser(
        prog="traj2rp",
        description="Trajectory logs to research RT Plans. Offline phantom use only.",
        allow_abbrev=False,
    )
    p.add_argument("--version", action="version", version=__version__)
    p.add_argument("--json", action="store_true", help="Machine-readable run status on stdout")
    subs = p.add_subparsers(dest="command", required=True)

    def sub(name, help):
        return subs.add_parser(name, help=help, description=help, allow_abbrev=False)

    def destination(cmd):
        cmd.add_argument(
            "--out", type=Path, required=True, help="New result directory. No overwrite."
        )

    def references(cmd):
        cmd.add_argument(
            "--omit-dose-references",
            action="store_true",
            help="Omit reference identities and links as in v0.2.0. Beam doses are always excluded.",
        )

    def confirm(cmd, *, required=True):
        cmd.add_argument(
            "--confirm-phantom",
            action="store_true",
            required=required,
            help="Confirm corresponding phantom inputs and an isolated nonclinical environment",
        )

    def mapping(cmd, *, required=True):
        cmd.add_argument(
            "--accept-experimental-mapping",
            action="store_true",
            required=required,
            help="Acknowledge the experimental scale-3 mapping",
        )
        cmd.add_argument(
            "--acknowledge-hold",
            action="store_true",
            help="Record review of positive MU at nonzero hold endpoints. No correction is applied.",
        )

    q = sub("convert", "Match binary logs and write both expected and actual phantom proxy RPs")
    q.add_argument("reference", type=Path, help="Original verification RP DICOM")
    q.add_argument("logs", type=Path, help="Directory for one acquisition, including subfolders")
    q.add_argument("--out", type=Path, help="New folder (default rp-pair beside the original RP)")
    q.add_argument("--group", type=int, help="Select if the RP has multiple fraction groups")
    references(q)
    flags = q.add_argument_group("Noninteractive confirmations after independent review")
    confirm(flags, required=False)
    mapping(flags, required=False)
    q = sub("doctor", "Check imports in the active Python environment")
    q.add_argument("--logs", action="store_true", help="Also load the pinned binary reader")
    q = sub("demo", "Create synthetic research inputs only, without any patient or treatment data")
    q.add_argument(
        "--large", action="store_true", help="Use 14,373 synthetic snapshots and 472 reference CPs"
    )
    destination(q)
    q = sub("init", "Build a case manifest from a reference RP. Check each beam assignment.")
    q.add_argument("reference", type=Path)
    q.add_argument(
        "--group", type=int, help="Required if the plan contains multiple fraction groups"
    )
    q.add_argument("--format", choices=("bin", "npz"), default="bin")
    q.add_argument("--out", type=Path, required=True, help="New case JSON file")
    for name, help in [
        ("preview", "Calculate geometry and review metrics without writing DICOM"),
        ("replay", "Recompute from local inputs and check against an existing matched RP"),
    ]:
        q = sub(name, help)
        q.add_argument("case", type=Path)
        references(q)
        if name == "replay":
            q.add_argument(
                "--baseline",
                type=Path,
                required=True,
                help="Already matched research RP for this channel/grid",
            )
        q.add_argument(
            "--kind",
            choices=("expected", "actual"),
            default="expected",
            help="Selected log channel (default expected)",
        )
        q.add_argument(
            "--grid",
            choices=("proxy", "full"),
            default="proxy",
            help="Original CP grid (default) or experimental snapshot grid",
        )
        destination(q)
    q = sub("export", "Reproduce a reviewed calculation, then write and check one unapproved RP")
    q.add_argument("case", type=Path)
    q.add_argument("--review", type=Path, required=True, help="Directory from preview or replay")
    confirm(q)
    mapping(q)
    destination(q)
    q = sub(
        "match",
        "Associate an existing toolkit research proxy with its corresponding phantom reference",
    )
    q.add_argument("--proxy", type=Path, required=True)
    q.add_argument("--reference", type=Path, required=True)
    confirm(q)
    destination(q)
    return p


def pair_findings(reviews):
    """Group related findings by beam so the operator sees sizes before confirming."""
    for kind, channel in reviews.items():
        for number, row in channel["beams"].items():
            notes = []
            if amount := row["positive_mu_touching_nonzero_hold"]:
                notes.append(f"{amount:.9g} MU adjacent to hold")
            for field, label in (("geometry", "raw"), ("output_geometry", "proxy")):
                if row[field]["negative_leaf_gap_count"]:
                    gap = row[field]["minimum_leaf_gap_mm"]
                    notes.append(f"minimum {label} MLC gap {gap:.6g} mm")
            if amount := row["proxy"]["raw_opposite_direction_positive_mu"]:
                notes.append(f"{amount:.9g} MU in raw gantry reversal approximated by proxy")
            if notes:
                yield f"{kind} | Beam {number} | " + ", ".join(notes)


def review_pair(a, reviews, logs, folder):
    """One local review for the pair. Never prompt on a machine-readable stream."""
    hold = any(r["hold_acknowledgement_required"] for r in reviews.values())
    confirmed = a.confirm_phantom and a.accept_experimental_mapping
    if confirmed and (not hold or a.acknowledge_hold):
        if not a.json:
            for msg in pair_findings(reviews):
                print("  " + msg)
        return True
    if a.json or not sys.stdin.isatty() or not sys.stdout.isatty():
        if not confirmed:
            raise ValueError(
                "Run convert in an interactive terminal without --json to review both plans. "
                "Noninteractive use requires --confirm-phantom and --accept-experimental-mapping."
            )
        affected = [
            f"{kind} beam {n} ({row['positive_mu_touching_nonzero_hold']:.9g} MU)"
            for kind, r in reviews.items()
            for n, row in r["beams"].items()
            if row["positive_mu_touching_nonzero_hold"] > 0
        ]
        raise ValueError(
            "Review positive MU touching hold endpoints before --acknowledge-hold. "
            + ", ".join(affected)
        )

    r = reviews["expected"]
    print("\nCheck the log assignments against the phantom delivery record.")
    print("Beam   Samples    Plan MU   Expected MU     Actual MU   Local file")
    for n, path in logs.items():
        row = r["beams"][str(n)]
        name = str(path.relative_to(folder))
        print(
            f"{n:4d}  {row['snapshots']:8d}  {row['planned_mu']:9.3f}  "
            f"{row['expected_mu']:12.6f}  {row['actual_mu']:12.6f}   {name!r}"
        )
    print_reference_summary(r["dose_references"])
    print(f"Both proxy plans use {r['output_cp']} control points and one fraction each.")
    if r["reference_fractions"] != 1:
        print(f"Reference has {r['reference_fractions']} fractions. Compare per fraction.")
    for msg in pair_findings(reviews):
        print("  " + msg)
    print("Confirm matching phantom inputs, isolated research use and experimental mapping.")
    if hold:
        print("Continuing acknowledges the hold findings. The samples remain unchanged.")
    try:
        return input("Confirm and write both RPs? [y/N] ").strip().lower() in ("y", "yes")
    except (EOFError, KeyboardInterrupt):
        return False


def print_reference_summary(summary):
    if summary["mode"] == "omit":
        print("Dose reference metadata omitted. No beam doses or prescription copied.")
    else:
        print(
            f"Dose references = {summary['references']} | "
            f"Beam UID links = {summary['beam_uid_links']} | Group links = {summary['fraction_links']}. "
            "No beam doses or prescription copied."
        )


def convert_pair(a):
    from .conversion import convert

    def review(reviews, logs, folder):
        accepted = review_pair(a, reviews, logs, folder)
        if accepted and not a.json:
            print("Writing and checking both RPs...", flush=True)
        return accepted

    if not a.json:
        print("Matching trajectory logs to the reference beams...", flush=True)
    dest, report = convert(
        a.reference,
        a.logs,
        group=a.group,
        out=a.out,
        review=review,
        preserve_dose_references=not a.omit_dose_references,
    )
    channels = report["channels"]
    base = channels["expected"]
    return {
        "beam_count": len(base["beams"]),
        "dose_references": base["roundtrip"]["dose_references"],
        "snapshots": base["snapshots"],
        "output_cp_per_plan": base["output_cp"],
        "reference_fractions": base["reference_fractions"],
        "reconstructed_fractions": 1,
        "expected_mu": channels["expected"]["selected_mu"],
        "actual_mu": channels["actual"]["selected_mu"],
        "expected_rp": str(dest / channels["expected"]["output"]),
        "actual_rp": str(dest / channels["actual"]["output"]),
        "report": str(dest / "conversion.json"),
        "numeric_readback_passed": all(
            r["roundtrip"]["numeric_roundtrip_passed"] for r in channels.values()
        ),
        "dicom_written": True,
        "findings": [f"{kind} | {msg}" for kind, r in channels.items() for msg in r["findings"]],
    }


def execute(a):
    from .association import match_proxy
    from .inputs import init_case, log_backend
    from .workflow import environment, export, preview, publication

    if a.command == "convert":
        return convert_pair(a)
    if a.command == "doctor":
        if a.logs:
            log_backend()
        return environment(a.logs)
    if a.command == "demo":
        from .demo import generate

        with publication(a.out) as stage:
            return generate(stage, a.large)
    if a.command == "init":
        return init_case(a.reference, a.out, a.group, a.format)
    if a.command == "match":
        with publication(a.out) as stage:
            report = match_proxy(a.proxy, a.reference, stage)
        c = report["serialization"]
        return dict(
            kind=report["kind"],
            output=report["output"],
            output_cp=c["total_control_points"],
            beam_count=c["beam_count"],
            selected_mu=c["total_mu"],
            unchanged_sequence_bytes=report["unchanged_sequence_bytes"],
            reference_fractions=report["reference_fractions"],
            reconstructed_fractions=1,
            log_replay=False,
        )
    if a.command == "export":
        report = export(
            a.case,
            a.review,
            a.out,
            confirm_phantom=a.confirm_phantom,
            accept_mapping=a.accept_experimental_mapping,
            acknowledge_hold=a.acknowledge_hold,
        )
    else:
        report = preview(
            a.case,
            a.out,
            kind=a.kind,
            grid=a.grid,
            baseline=getattr(a, "baseline", None),
            preserve_dose_references=not a.omit_dose_references,
        )
    keys = (
        "kind",
        "grid",
        "findings",
        "snapshots",
        "output_cp",
        "selected_mu",
        "reference_fractions",
        "reconstructed_fractions",
        "positive_mu_touching_nonzero_hold",
        "hold_acknowledgement_required",
        "dicom_written",
        "dose_references",
        "output",
        "output_sha256",
    )
    return {
        **{k: report[k] for k in keys if k in report},
        "beam_count": len(report["beams"]),
        "baseline_checked": a.command == "replay",
    }


def main(argv=None):
    a = parser().parse_args(argv)
    try:
        result = execute(a)
    except (
        ValueError,
        KeyError,
        IndexError,
        TypeError,
        AttributeError,
        OSError,
        EOFError,
        ImportError,
        OverflowError,
        RuntimeError,
        BadZipFile,
    ) as exc:
        if isinstance(exc, OSError):
            message = "Could not read an input or create the output. Check paths, access and available space."
        elif isinstance(exc, ImportError):
            message = "Missing dependency. Install the appropriate requirements in this Python environment."
        else:
            message = str(exc) or type(exc).__name__
        if a.json:
            print(json.dumps({"ok": False, "command": a.command, "error": message}))
        else:
            print(f"traj2rp {a.command} failed: {message}", file=sys.stderr)
        return 1
    if a.json:
        print(json.dumps({"ok": True, "command": a.command, **result}, allow_nan=False))
    elif a.command == "convert":
        print(
            f"Both research RPs passed numeric readback. {result['beam_count']} beams, "
            f"{result['output_cp_per_plan']} control points and one fraction each."
        )
        print_reference_summary(result["dose_references"])
        print(f"  Expected   {result['expected_rp']}")
        print(f"  Actual     {result['actual_rp']}")
        print(f"  Report     {result['report']}")
    else:
        print(f"traj2rp {__version__} | {a.command} complete | offline phantom research only")
        for key, value in result.items():
            if key == "dose_references":
                print_reference_summary(value)
                continue
            if key == "findings":
                for line in value:
                    print("  REVIEW | " + line)
                continue
            print(f"  {key.replace('_', ' ')} = {value}")
        if result.get("reference_fractions", 1) != 1:
            print(
                "  Compare per fraction. The reference and reconstruction have different fraction counts."
            )
        if result.get("hold_acknowledgement_required") and a.command != "export":
            print("  Review nonzero hold endpoints before any export.")
        if result.get("grid") == "full":
            print("  Snapshot-grid RP is experimental. TPS import may fail.")
        if hasattr(a, "out"):
            print(f"  Saved to {a.out}")
    return 0
