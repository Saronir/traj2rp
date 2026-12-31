"""Offline numeric readback of a full research RTPLAN; never clinical validation."""

from __future__ import annotations

import math

from .parse_rtplan import indexed, validate_plan
from .validate_rtplan import validate_beam, validate_common


def validate_full(
    ds,
    mapped_by_beam,
    kind,
    fraction_group,
    source,
    *,
    missing_type2=None,
    preserve_dose_references=True,
):
    beams, groups = validate_plan(ds)
    src_beams, src_groups = validate_plan(source)
    if set(groups) != {fraction_group} or fraction_group not in src_groups:
        raise ValueError("Exactly one selected source fraction group expected")
    group = groups[fraction_group]
    source_refs = indexed(src_groups[fraction_group].ReferencedBeamSequence, "ReferencedBeamNumber")
    refs = indexed(group.ReferencedBeamSequence, "ReferencedBeamNumber")
    if not (set(beams) == set(refs) == set(mapped_by_beam) == set(source_refs)):
        raise ValueError("Source, mapped, reconstructed and fraction reference beam sets differ")
    if int(group.NumberOfFractionsPlanned) != 1 or int(group.NumberOfBeams) != len(beams):
        raise ValueError("Expected one reconstructed fraction with all selected beams")
    refs_summary = validate_common(
        ds, source, missing_type2=missing_type2, preserve_dose_references=preserve_dose_references
    )
    setup = indexed(ds.get("PatientSetupSequence", []), "PatientSetupNumber")
    src_setup = indexed(source.get("PatientSetupSequence", []), "PatientSetupNumber")
    report = {
        "schema": "dosimetry.full_plan_validation.v1",
        "clinical_validation": False,
        "numeric_roundtrip_passed": True,
        "kind": kind,
        "fraction_group_number": fraction_group,
        "beam_count": len(beams),
        "fractions": 1,
        "dose_references": refs_summary,
        "beams": {},
    }
    totals = []
    if len({str(b.get("BeamName", "")) for b in beams.values()}) != len(beams):
        raise ValueError("Reconstructed beam labels must be distinct")
    for n, beam in beams.items():
        orig = src_beams[n]
        for k in (
            "TreatmentMachineName",
            "PrimaryDosimeterUnit",
            "RadiationType",
            "BeamType",
            "TreatmentDeliveryType",
            "SourceAxisDistance",
            "PrimaryFluenceModeSequence",
            "BeamLimitingDeviceSequence",
            "ReferencedPatientSetupNumber",
            "HighDoseTechniqueType",
        ):
            if orig.get(k) != beam.get(k):
                raise ValueError(f"Beam {n}: original beam metadata changed: {k}")
        if "ReferencedPatientSetupNumber" in beam:
            sn = int(beam.ReferencedPatientSetupNumber)
            if sn not in setup or sn not in src_setup:
                raise ValueError(f"Beam {n}: missing referenced setup")
            for k in (
                "PatientPosition",
                "PatientAdditionalPosition",
                "SetupTechnique",
                "TableTopVerticalSetupDisplacement",
                "TableTopLongitudinalSetupDisplacement",
                "TableTopLateralSetupDisplacement",
            ):
                if setup[sn].get(k) != src_setup[sn].get(k):
                    raise ValueError(f"Beam {n}: altered patient setup metadata {k}")
        r = validate_beam(ds, mapped_by_beam[n], kind, n, fraction_group, source)
        report["beams"][str(n)] = r
        totals.append(r["final_mu"])
    report["total_control_points"] = sum(v["control_points"] for v in report["beams"].values())
    report["total_mu"] = math.fsum(totals)
    report["mapped_total_mu"] = math.fsum(
        float(v["cumulative_mu_" + kind][-1]) for v in mapped_by_beam.values()
    )
    report["total_mu_residual"] = report["total_mu"] - report["mapped_total_mu"]
    if abs(report["total_mu_residual"]) > max(1, len(beams)) * 1e-7:
        raise ValueError("Total MU roundtrip mismatch")
    return report
