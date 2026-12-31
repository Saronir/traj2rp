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

    def confirm(cmd):
        cmd.add_argument(
            "--confirm-phantom",
            action="store_true",
            required=True,
            help="Confirm corresponding phantom inputs and an isolated nonclinical environment",
        )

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
    q.add_argument(
        "--accept-experimental-mapping",
        action="store_true",
        required=True,
        help="Acknowledge the experimental scale-3 mapping",
    )
    q.add_argument(
        "--acknowledge-hold",
        action="store_true",
        help="Record review of positive MU at nonzero hold endpoints. No correction is applied.",
    )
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


def execute(a):
    from .association import match_proxy
    from .inputs import init_case, log_backend
    from .workflow import environment, export, preview, publication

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
            a.case, a.out, kind=a.kind, grid=a.grid, baseline=getattr(a, "baseline", None)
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
    else:
        print(f"traj2rp {__version__} | {a.command} complete | offline phantom research only")
        for key, value in result.items():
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
