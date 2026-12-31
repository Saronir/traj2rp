"""One original phantom RP and an unordered directory of binary logs to two proxies."""

from __future__ import annotations

import os
from pathlib import Path

from .coordinate_transform import prepare, read_profile
from .inputs import PROFILE, Case, dump, read_trajectory, reference, select_group
from .parse_rtplan import read_beam
from .reconstruct_rtplan import digest
from .workflow import build_channels, publication

CHANNELS = ("expected", "actual")


def _walk_error(exc):
    raise ValueError("Cannot inspect all log subfolders. Check read permissions.") from exc


def binary_files(folder):
    """Require the complete acquisition. Never silently drop a surplus or broken log."""
    if not folder.is_dir():
        raise ValueError("The second argument must be the directory containing the .bin files.")
    paths = []
    for root, _, files in os.walk(folder, onerror=_walk_error, followlinks=False):
        for name in files:
            path = Path(root) / name
            if path.suffix.lower() == ".bin":
                if not path.is_file():
                    raise ValueError("A .bin entry is missing or is not a regular file.")
                paths.append(path)
    return sorted(paths)


def unique_assignment(candidates):
    """Peel forced pairs from a square beam/log graph without guessing a ranking.

    If every remaining beam has at least two choices, any perfect matching
    would have an alternating cycle and hence a second solution.
    """
    choices = {n: set(paths) for n, paths in candidates.items()}
    result = {}
    while choices:
        n = min(choices, key=lambda key: len(choices[key]))
        if not choices[n]:
            raise ValueError(f"No distinct matching log for beam {n}. Check the acquisition.")
        if len(choices[n]) != 1:
            raise ValueError(
                f"No unique log assignment for beams {sorted(choices)}. "
                "Check the acquisition or use an independently verified manifest."
            )
        result[n] = choices.pop(n).pop()
        for paths in choices.values():
            paths.discard(result[n])
    return {n: result[n] for n in candidates}


def match_directory(plan, folder, group=None):
    """Use the existing profile checks on candidate pairs, then require a unique bijection."""
    hashes = {"reference": digest(plan), "mapping": digest(PROFILE)}
    source = reference(plan)
    group, beams = select_group(source, group)
    paths = binary_files(folder)
    if len(paths) != len(beams):
        raise ValueError(
            f"Found {len(paths)} .bin files for {len(beams)} beams. "
            "Point to one acquisition with one complete file per beam, including subfolders."
        )
    by_path = {path: digest(path) for path in paths}
    if len(set(by_path.values())) != len(paths):
        raise ValueError("Duplicate trajectory bytes. Supply one different log per beam.")
    profile = read_profile(PROFILE)
    limit = profile["diagnostic_guards"]["max_relative_mu_difference"]
    plans = {n: read_beam(source, n, group) for n in beams}
    candidates = {n: [] for n in beams}
    for index, path in enumerate(paths, 1):
        try:
            log, meta = read_trajectory(path)
        except ValueError as exc:
            raise ValueError(f"Binary file {index} of {len(paths)}: {exc}") from exc
        # MU is only a cheap prefilter. The full geometry, including both static
        # angle checks, must also agree. Never break a tie with a filename.
        mu = log["mu_expected"][-1] - log["mu_expected"][0]
        reasons = []
        accepted = False
        for n, (arrays, info) in plans.items():
            if abs(mu / arrays["cumulative_mu"][-1] - 1) > limit:
                continue
            try:
                prepare(arrays, info, log, meta, profile)
            except ValueError as exc:
                reasons.append(f"beam {n} {exc}")
                continue
            candidates[n].append(path)
            accepted = True
        if not accepted:
            detail = ", ".join(reasons) or "expected MU differs from every planned beam"
            raise ValueError(
                f"No compatible beam for log with {meta['snapshot_count']} snapshots "
                f"and {mu:.6f} expected MU. {detail}"
            )
    assigned = unique_assignment(candidates)
    hashes.update({f"beam_{n}": by_path[path] for n, path in assigned.items()})
    return Case(None, plan, group, assigned), hashes


def output_folder(plan, out):
    if out is not None:
        return Path(out).expanduser().absolute()
    out = plan.parent / "rp-pair"
    i = 2
    while os.path.lexists(out):
        out = plan.parent / f"rp-pair-{i}"
        i += 1
    return out


def convert(plan, folder, *, review, out=None, group=None, preserve_dose_references=True):
    """Review both channels together. Publish both checked plans or neither.

    The review callback must explicitly confirm the phantom context, experimental
    mapping and any hold findings. No case file or previously exported plan is used.
    """
    plan = Path(plan).expanduser().absolute()
    folder = Path(folder).expanduser().absolute()
    if not plan.is_file():
        raise ValueError("The first argument must be the original phantom RP DICOM file.")
    dest = output_folder(plan, out)
    if os.path.lexists(dest):
        raise ValueError("Output exists. Omit --out for a fresh folder or choose another path.")
    case, matched = match_directory(plan, folder, group)
    runs = build_channels(case, CHANNELS, preserve_dose_references=preserve_dose_references)
    if any(run.review["sha256"] != matched for run in runs.values()):
        raise ValueError("Inputs changed during beam assignment. Check files and retry.")
    reviews = {kind: run.review for kind, run in runs.items()}
    if review(reviews, case.logs, folder) is not True:
        raise ValueError("Conversion cancelled. No plans written.")
    if case.fingerprints() != matched or binary_files(folder) != sorted(case.logs.values()):
        raise ValueError("Inputs changed during review. Check files and retry.")
    report = {
        "schema": "traj2rp.convert.v1",
        "assignment": "Unique complete match using MU and profile geometry",
        "phantom_confirmed": True,
        "experimental_mapping_accepted": True,
        "approval_status": "UNAPPROVED",
        "plan_intent": "RESEARCH",
        "baseline_checked": False,
        "channels": {},
    }
    with publication(dest) as stage:
        used_uids = set()
        for kind, run in runs.items():
            written = run.write_rp(stage, used_uids=used_uids)
            report["channels"][kind] = {
                **run.review,
                "schema": "traj2rp.convert.channel.v1",
                "dicom_written": True,
                "hold_acknowledged": run.review["hold_acknowledgement_required"],
                **written,
            }
        (stage / "conversion.json").write_text(dump(report), encoding="utf-8")
    return dest, report
