"""Numeric preview and optional isolated research reconstruction of all beams in a fraction."""

from __future__ import annotations

from pydicom.sequence import Sequence
from pydicom.uid import generate_uid

from . import __version__
from .compare_joint_mappings import candidate_id, combine
from .compare_plan_log import compare
from .coordinate_transform import prepare
from .dose_references import reference_metadata
from .inputs import read_trajectory
from .parse_rtplan import indexed, read_beam, validate_plan
from .reconstruct_rtplan import check_source_identity, create_plan, digest, template_parameters


def beam_order(source, fg, paths):
    beams, groups = validate_plan(source)
    if fg not in groups:
        raise ValueError("Requested fraction group not in source")
    group = groups[fg]
    refs = indexed(group.ReferencedBeamSequence, "ReferencedBeamNumber")
    if set(refs) != set(paths):
        raise ValueError(
            f"Manifest must cover selected group exactly: expected {sorted(refs)}, received {sorted(paths)}"
        )
    if not set(refs) <= set(beams):
        raise ValueError("Source fraction contains missing beam references")
    if "NumberOfBeams" in group and int(group.NumberOfBeams) != len(refs):
        raise ValueError("Source NumberOfBeams disagrees with references")
    if int(group.get("NumberOfBrachyApplicationSetups", 0) or 0):
        raise ValueError("Mixed brachy/beam group unsupported")
    return list(refs)


def compose_full(
    source, fg, order, plans, metadata, mapped, kind, *, preserve_dose_references=True
):
    """Reuse the single-beam writer, then assemble all selected beam sequences and references."""
    pieces = []
    for n in order:
        piece = create_plan(source, n, fg, plans[n], metadata[n], mapped[n], kind)
        rb = piece.BeamSequence[0]
        rb.BeamName = f"LOG_{kind[0].upper()}_{n}"
        if len(rb.BeamName) > 16:
            raise ValueError("Beam label exceeds DICOM SH limit")
        pieces.append(piece)
    plan = pieces[0]
    all_beams = [p.BeamSequence[0] for p in pieces]
    all_refs = [p.FractionGroupSequence[0].ReferencedBeamSequence[0] for p in pieces]
    setups = {}
    for piece in pieces:
        for st in piece.get("PatientSetupSequence", []):
            num = int(st.PatientSetupNumber)
            if num in setups and st != setups[num]:
                raise ValueError("Conflicting copied patient setup records")
            setups[num] = st
    plan.BeamSequence = Sequence(all_beams)
    plan.FractionGroupSequence[0].ReferencedBeamSequence = Sequence(all_refs)
    plan.FractionGroupSequence[0].NumberOfBeams = len(all_beams)
    reference_metadata(source, fg, preserve_dose_references).apply(plan)
    if setups:
        plan.PatientSetupSequence = Sequence(list(setups.values()))
    plan.SOPInstanceUID = generate_uid()
    plan.file_meta.MediaStorageSOPInstanceUID = plan.SOPInstanceUID
    plan.SeriesInstanceUID = generate_uid()
    plan.SeriesNumber = 901 if kind == "actual" else 902
    plan.SoftwareVersions = __version__
    plan.RTPlanLabel = f"LOG_{kind[0].upper()}_FULL_MC"
    plan.RTPlanName = f"Experimental full log-{kind} research plan"
    return plan


def prepare_full(source, fg, paths, profile):
    order = beam_order(source, fg, paths)
    plans, metadata, mappings, reports, diagnostics = {}, {}, {}, {}, []
    hashes = set()
    contexts = set()
    for n in order:
        lp = paths[n]
        try:
            h = digest(lp)
            if h in hashes:
                raise ValueError("Duplicate trajectory bytes assigned to multiple beams")
            hashes.add(h)
            log, lm = read_trajectory(lp)
            if "_binary_context" in lm:
                contexts.add(lm.pop("_binary_context"))
                if len(contexts) > 1:
                    raise ValueError("Binary logs contain conflicting source identifiers")
            plan, pm = read_beam(source, n, fg)
            mapped, report = prepare(plan, pm, log, lm, profile)
            d, _ = compare(plan, log, pm, lm, "normalized")
            diagnostics.append(d)
            report["sampling_interval_ms"] = lm["sampling_interval_ms"]
            report["trajectory_sha256"] = h
            report["trajectory_format"] = lp.suffix.lower()[1:]
            if report["trajectory_format"] == "npz":
                report["trajectory_metadata_sha256"] = digest(lp.with_name("summary.json"))
            report["planned_mu"] = pm["beam_mu_per_fraction"]
            report["planned_control_points"] = pm["control_point_count"]
            check_source_identity(source)
            template_parameters(source, n, fg, plan, pm)
            report["writer_preflight"] = {"passed": True, "note": "Template subset only"}
            plans[n], metadata[n], mappings[n], reports[n] = plan, pm, mapped, report
        except (OSError, KeyError, ValueError, TypeError, IndexError) as e:
            raise ValueError(f"Beam {n}: {e}") from e
    joint = combine(diagnostics)
    for axis, row in joint["best_candidates"].items():
        if not row["distinct_winner"]:
            raise ValueError(f"Joint candidate remains ambiguous for {axis}")
        if candidate_id(row["best"]["mapping"]) != candidate_id(profile["mappings"][axis]):
            raise ValueError(f"Profile disagrees with recomputed joint winner for {axis}")
    return order, plans, metadata, mappings, reports, diagnostics, joint
