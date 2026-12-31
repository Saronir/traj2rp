"""Read-only conventional photon RT Plan extraction for research comparison."""

from __future__ import annotations

import math

import numpy as np
from pydicom.uid import RTPlanStorage

SCHEMA = "dosimetry.rtplan.v1"
SCALARS = {
    "gantry_deg": "GantryAngle",
    "collimator_deg": "BeamLimitingDeviceAngle",
    "couch_rotation_deg": "PatientSupportAngle",
    "couch_vertical_mm": "TableTopVerticalPosition",
    "couch_longitudinal_mm": "TableTopLongitudinalPosition",
    "couch_lateral_mm": "TableTopLateralPosition",
    "couch_pitch_deg": "TableTopPitchAngle",
    "couch_roll_deg": "TableTopRollAngle",
    "gantry_pitch_deg": "GantryPitchAngle",
    "table_eccentric_deg": "TableTopEccentricAngle",
    "table_eccentric_axis_mm": "TableTopEccentricAxisDistance",
    "energy_nominal_mev": "NominalBeamEnergy",
    "dose_rate_set": "DoseRateSet",
    "ssd_mm": "SourceToSurfaceDistance",
}
DIRECTIONS = {
    "gantry_direction": "GantryRotationDirection",
    "collimator_direction": "BeamLimitingDeviceRotationDirection",
    "couch_direction": "PatientSupportRotationDirection",
    "couch_pitch_direction": "TableTopPitchRotationDirection",
    "couch_roll_direction": "TableTopRollRotationDirection",
    "table_eccentric_direction": "TableTopEccentricRotationDirection",
    "gantry_pitch_direction": "GantryPitchRotationDirection",
}
DEVICES = {"X", "Y", "ASYMX", "ASYMY", "MLCX", "MLCY"}


def num(v, name, optional=False):
    if v is None or (isinstance(v, str) and not v.strip()):
        if optional:
            return float("nan")
        raise ValueError(f"Missing {name}")
    try:
        f = float(v)
    except (ValueError, TypeError) as e:
        raise ValueError(f"Invalid {name}") from e
    if not math.isfinite(f):
        raise ValueError(f"Nonfinite {name}")
    return f


def integer(v, name):
    f = num(v, name)
    if f != int(f):
        raise ValueError(f"Noninteger {name}")
    return int(f)


def vector(v, length, name, optional=False):
    if v is None or (isinstance(v, str) and not v.strip()):
        if optional:
            return np.full(length, np.nan)
        raise ValueError(f"Missing {name}")
    arr = np.asarray(v, dtype=float)
    if arr.shape != (length,) or not np.isfinite(arr).all():
        raise ValueError(f"Invalid {name}; expected {length} finite values")
    return arr


def indexed(items, key):
    out = {}
    for item in items:
        k = integer(getattr(item, key, None), key)
        if k in out:
            raise ValueError(f"Duplicate {key} {k}")
        out[k] = item
    return out


def validate_plan(ds):
    if (
        str(getattr(ds, "SOPClassUID", "")) != str(RTPlanStorage)
        or getattr(ds, "Modality", "") != "RTPLAN"
    ):
        raise ValueError("Input is not a conventional DICOM RT Plan Storage object")
    beams = indexed(getattr(ds, "BeamSequence", []), "BeamNumber")
    groups = indexed(getattr(ds, "FractionGroupSequence", []), "FractionGroupNumber")
    if not beams or not groups:
        raise ValueError("Missing BeamSequence or FractionGroupSequence")
    return beams, groups


def inventory(ds):
    beams, groups = validate_plan(ds)
    out = {"schema": SCHEMA, "beams": [], "fraction_groups": []}
    for number, b in beams.items():
        out["beams"].append(
            dict(
                beam_number=number,
                beam_type=str(b.get("BeamType", "")),
                radiation_type=str(b.get("RadiationType", "")),
                delivery_type=str(b.get("TreatmentDeliveryType", "")),
                primary_dosimeter_unit=str(b.get("PrimaryDosimeterUnit", "")),
                control_points=integer(b.get("NumberOfControlPoints", 0), "NumberOfControlPoints"),
            )
        )
    for number, g in groups.items():
        refs = indexed(g.get("ReferencedBeamSequence", []), "ReferencedBeamNumber")
        row = dict(
            fraction_group_number=number, number_of_fractions_planned=None, referenced_beams=[]
        )
        if g.get("NumberOfFractionsPlanned") not in (None, ""):
            row["number_of_fractions_planned"] = integer(
                g.NumberOfFractionsPlanned, "NumberOfFractionsPlanned"
            )
        for bnum, ref in refs.items():
            mu = num(ref.get("BeamMeterset"), "BeamMeterset", optional=True)
            row["referenced_beams"].append(
                dict(beam_number=bnum, beam_meterset=None if np.isnan(mu) else mu)
            )
        out["fraction_groups"].append(row)
    return out


def read_beam(ds, beam_number, fraction_group_number):
    beams, groups = validate_plan(ds)
    if beam_number not in beams or fraction_group_number not in groups:
        raise ValueError("Unknown beam/fraction group number")
    b = beams[beam_number]
    fg = groups[fraction_group_number]
    refs = indexed(fg.get("ReferencedBeamSequence", []), "ReferencedBeamNumber")
    if beam_number not in refs:
        raise ValueError("Beam not referenced by this fraction group")
    if b.get("RadiationType") != "PHOTON":
        raise ValueError("Only conventional photon beams supported")
    if b.get("TreatmentDeliveryType", "TREATMENT") not in ("TREATMENT", "CONTINUATION"):
        raise ValueError("Non-treatment beam not supported")
    if b.get("PrimaryDosimeterUnit") != "MU":
        raise ValueError("Explicit PrimaryDosimeterUnit=MU required")
    if str(b.get("EnhancedRTBeamLimitingDeviceDefinitionFlag", "NO")) != "NO":
        raise ValueError("Enhanced beam limiting devices are not supported")
    if b.get("EnhancedRTBeamLimitingDeviceSequence"):
        raise ValueError("Enhanced beam limiting device geometry is not supported")
    beam_mu = num(refs[beam_number].get("BeamMeterset"), "BeamMeterset")
    if beam_mu <= 0:
        raise ValueError("Positive beam meterset required")
    final = num(b.get("FinalCumulativeMetersetWeight"), "FinalCumulativeMetersetWeight")
    if final <= 0:
        raise ValueError("Positive FinalCumulativeMetersetWeight required")
    cp = list(b.get("ControlPointSequence", []))
    n = integer(b.get("NumberOfControlPoints"), "NumberOfControlPoints")
    if n != len(cp) or n < 2:
        raise ValueError("Invalid control point count")
    ids = np.array([integer(p.get("ControlPointIndex"), "ControlPointIndex") for p in cp])
    if not np.array_equal(ids, np.arange(n)):
        raise ValueError("ControlPointIndex must be contiguous and start at zero")
    weights = np.array(
        [num(p.get("CumulativeMetersetWeight"), "CumulativeMetersetWeight") for p in cp]
    )
    tol = max(1e-10, abs(final) * 1e-9)
    if abs(weights[0]) > tol or abs(weights[-1] - final) > tol or np.any(np.diff(weights) < 0):
        raise ValueError(
            "Cumulative meterset weights must begin at 0, end at declared final weight, and not decrease"
        )
    if np.any(weights < 0) or np.any(weights > final + tol):
        raise ValueError("Cumulative meterset weight outside range")
    cumulative = beam_mu * weights / final
    a = dict(
        control_point_index=ids.astype(np.int64),
        cumulative_meterset_weight=weights,
        normalized_meterset=weights / final,
        cumulative_mu=cumulative,
        interval_start_cp=ids[:-1],
        interval_end_cp=ids[1:],
        interval_mu=np.diff(cumulative),
    )
    warnings = []
    for key, tag in SCALARS.items():
        values = []
        present = []
        current = np.nan
        for item in cp:
            has = tag in item
            if has:
                current = num(item.get(tag), tag, optional=True)
            values.append(current)
            present.append(has)
        a[key] = np.array(values, dtype=float)
        a[key + "_explicit"] = np.array(present, dtype=bool)
        if key in ("gantry_deg", "collimator_deg") and not np.isfinite(a[key]).all():
            raise ValueError(f"{tag} missing or unknown")
        if not present[0] and any(present):
            warnings.append(f"{tag} first appears after CP0; earlier values are unknown.")
    for key, tag in DIRECTIONS.items():
        vals = []
        present = []
        current = ""
        for item in cp:
            has = tag in item
            if has:
                current = str(item.get(tag) or "")
            if current not in ("", "CW", "CC", "NONE"):
                raise ValueError(f"Unsupported {tag} value")
            vals.append(current)
            present.append(has)
        a[key] = np.asarray(vals, dtype="<U4")
        a[key + "_explicit"] = np.array(present, dtype=bool)
    for name in ("gantry", "collimator"):
        if not a[name + "_direction"][0]:
            warnings.append(
                f"{name} rotation direction is missing at CP0; do not infer delivery direction."
            )
    v = np.full(3, np.nan)
    xyz = []
    present = []
    for item in cp:
        has = "IsocenterPosition" in item
        if has:
            v = vector(item.get("IsocenterPosition"), 3, "IsocenterPosition", optional=True)
        xyz.append(v.copy())
        present.append(has)
    a["isocenter_patient_mm"] = np.stack(xyz)
    a["isocenter_patient_mm_explicit"] = np.array(present, bool)
    devices = {}
    for d in b.get("BeamLimitingDeviceSequence", []):
        k = str(d.get("RTBeamLimitingDeviceType", ""))
        if k not in DEVICES:
            raise ValueError(f"Unsupported beam limiting device type {k!r}")
        if k in devices:
            raise ValueError(f"Duplicate device {k}")
        pairs = integer(d.get("NumberOfLeafJawPairs"), "NumberOfLeafJawPairs")
        if pairs <= 0 or (not k.startswith("MLC") and pairs != 1):
            raise ValueError(f"Invalid pair count for {k}")
        bounds = None
        if k.startswith("MLC"):
            bounds = vector(d.get("LeafPositionBoundaries"), pairs + 1, "LeafPositionBoundaries")
            if np.any(np.diff(bounds) <= 0):
                raise ValueError("Non-increasing MLC boundaries")
            a[f"device_{k}_boundaries_mm"] = bounds
        dist = num(
            d.get("SourceToBeamLimitingDeviceDistance"),
            "SourceToBeamLimitingDeviceDistance",
            optional=True,
        )
        devices[k] = {
            "type": k,
            "pair_count": pairs,
            "position_order": "IEC subscript order, bank 1 then bank 2",
            "source_to_device_distance_mm": float(dist) if np.isfinite(dist) else None,
        }
    if not devices:
        raise ValueError("No conventional beam limiting devices")
    current = {}
    all_pos = {k: [] for k in devices}
    all_present = {k: [] for k in devices}
    for i, item in enumerate(cp):
        seen = set()
        for d in item.get("BeamLimitingDevicePositionSequence", []):
            k = str(d.get("RTBeamLimitingDeviceType", ""))
            if k not in devices or k in seen:
                raise ValueError(f"Unknown or repeated device {k} at CP {i}")
            current[k] = vector(
                d.get("LeafJawPositions"), 2 * devices[k]["pair_count"], "LeafJawPositions"
            )
            seen.add(k)
        if i == 0 and set(current) != set(devices):
            raise ValueError("First control point must contain all declared device positions")
        for k in devices:
            all_pos[k].append(current[k].copy())
            all_present[k].append(k in seen)
    for k in devices:
        a[f"device_{k}_positions_mm"] = np.stack(all_pos[k])
        a[f"device_{k}_explicit"] = np.array(all_present[k], dtype=bool)
    modifiers = {}
    for tag in ("NumberOfWedges", "NumberOfCompensators", "NumberOfBlocks", "NumberOfBoli"):
        v = b.get(tag)
        if v is not None and v != "":
            count = integer(v, tag)
            modifiers[tag] = count
            if count:
                warnings.append(f"{tag}={count}; modifier geometry is not modeled by this reader.")
    if b.get("ApplicatorSequence"):
        warnings.append("Applicator accessories present; not modeled.")
    sad = num(b.get("SourceAxisDistance"), "SourceAxisDistance", optional=True)
    if not np.isfinite(a["energy_nominal_mev"]).all():
        warnings.append("Nominal beam energy unknown at some control points.")
    s = dict(
        schema=SCHEMA,
        beam_number=beam_number,
        fraction_group_number=fraction_group_number,
        beam_type=str(b.get("BeamType", "")),
        radiation_type="PHOTON",
        primary_dosimeter_unit="MU",
        source_axis_distance_mm=float(sad) if np.isfinite(sad) else None,
        control_point_count=n,
        beam_mu_per_fraction=beam_mu,
        final_cumulative_meterset_weight=final,
        total_interval_mu=float(a["interval_mu"].sum()),
        positive_mu_intervals=int(np.count_nonzero(a["interval_mu"] > 0)),
        zero_mu_intervals=int(np.count_nonzero(a["interval_mu"] == 0)),
        devices=list(devices.values()),
        modifiers=modifiers,
        coordinate_policy="Raw DICOM IEC beam-limiting device positions, angles and patient isocenter; no log-to-IEC mapping",
        meterset_policy="BeamMeterset times CumulativeMetersetWeight / FinalCumulativeMetersetWeight; unrounded, no machine resolution assumption",
        inheritance_policy="Absent attributes and device items carry forward known previous values; explicit empty scalar means unknown; never impute zeros",
        source_isocenter_in_patient_coordinates=True,
        warning_policy="Research extraction only; no RTPLAN generated or modified",
        warnings=warnings,
    )
    return a, s
