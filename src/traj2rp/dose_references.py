"""Copy reference identities and locations, never reference doses, into a research RP."""

from __future__ import annotations

from dataclasses import dataclass, field

from pydicom.datadict import dictionary_VR
from pydicom.sequence import Sequence
from pydicom.uid import UID

from .parse_rtplan import indexed, integer, validate_plan, vector
from .reconstruct_rtplan import copy_tags, item

# PS3.3 C.8.8.10. All are scalar elements (including the three DS coordinates).
# Rebuilding each item prevents private tags, prescriptions, OAR limits and
# calculated quantities from following a reference into the one-fraction plan.
IDENTITY = (
    "DoseReferenceNumber",
    "DoseReferenceUID",
    "DoseReferenceStructureType",
    "DoseReferenceDescription",
    "DoseReferenceType",
)


@dataclass
class DoseReferences:
    definitions: Sequence = field(default_factory=Sequence)
    fraction_links: Sequence = field(default_factory=Sequence)
    beam_uids: dict[int, str] = field(default_factory=dict)

    def summary(self, preserve):
        """No reference descriptions, UIDs, coordinates or ROI numbers in reports."""
        return {
            "mode": "metadata" if preserve else "omit",
            "references": len(self.definitions),
            "fraction_links": len(self.fraction_links),
            "beam_uid_links": len(self.beam_uids),
            "beam_doses_copied": False,
            "prescription_copied": False,
        }

    def apply(self, plan):
        """Only called on a freshly composed single-group plan."""
        group = plan.FractionGroupSequence[0]
        if self.definitions:
            plan.DoseReferenceSequence = self.definitions
        if self.fraction_links:
            group.ReferencedDoseReferenceSequence = self.fraction_links
        for ref in group.ReferencedBeamSequence:
            uid = self.beam_uids.get(int(ref.ReferencedBeamNumber))
            if uid:
                ref.ReferencedDoseReferenceUID = uid


def _definition(src, has_structure_set):
    structure = src.get("DoseReferenceStructureType")
    if src.get("DoseReferenceType") not in ("ORGAN_AT_RISK", "TARGET"):
        raise ValueError("Missing or unsupported DoseReferenceType")
    if structure == "COORDINATES":
        vector(src.get("DoseReferencePointCoordinates"), 3, "DoseReferencePointCoordinates")
        location = ("DoseReferencePointCoordinates",)
    elif structure in ("POINT", "VOLUME"):
        if not has_structure_set:
            raise ValueError("Referenced ROI requires an RT Structure Set")
        integer(src.get("ReferencedROINumber"), "ReferencedROINumber")
        location = ("ReferencedROINumber",)
    elif structure == "SITE":
        location = ()
    else:
        raise ValueError("Missing or unsupported DoseReferenceStructureType")
    # Never let a malformed explicit VR turn an allowed field into a nested
    # sequence. The generic copy helper also handles SQs for beam geometry.
    for key in IDENTITY + location:
        if key in src:
            elem = src[key]
            max_vm = 3 if key == "DoseReferencePointCoordinates" else 1
            if elem.VR != dictionary_VR(elem.tag) or elem.VM > max_vm:
                raise ValueError(f"Invalid dose reference element {key}")
    out = item()
    copy_tags(src, out, IDENTITY + location)
    return out


def reference_metadata(source, group_number, preserve=True):
    """Select only explicit links from the requested group, keyed by beam number."""
    result = DoseReferences()
    if not preserve:
        return result
    _, groups = validate_plan(source)
    if group_number not in groups:
        raise ValueError("Requested fraction group not in source")
    group = groups[group_number]
    definitions = indexed(source.get("DoseReferenceSequence", []), "DoseReferenceNumber")
    uids = set()
    for src in definitions.values():
        definition = _definition(src, bool(source.get("ReferencedStructureSetSequence")))
        uid = definition.get("DoseReferenceUID")
        if uid:
            if not UID(str(uid)).is_valid or uid in uids:
                raise ValueError("Invalid or duplicate DoseReferenceUID")
            uids.add(uid)
        result.definitions.append(definition)

    links = indexed(
        group.get("ReferencedDoseReferenceSequence", []), "ReferencedDoseReferenceNumber"
    )
    for number in links:
        if number not in definitions:
            raise ValueError("Unresolved fraction group ReferencedDoseReferenceNumber")
        result.fraction_links.append(item(ReferencedDoseReferenceNumber=number))

    for n, ref in indexed(group.ReferencedBeamSequence, "ReferencedBeamNumber").items():
        uid = ref.get("ReferencedDoseReferenceUID")
        if uid:
            if uid not in uids:
                raise ValueError(f"Beam {n}: unresolved ReferencedDoseReferenceUID")
            result.beam_uids[n] = str(uid)
    return result


def validate_references(plan, source, preserve):
    """Check exact values and locations, including missing links after serialization.

    Only a previous baseline may have no metadata despite a populated source.
    Never accept a partial or modified set of definitions or beam links.
    """
    group = plan.FractionGroupSequence[0]
    if preserve is None:
        preserve = "DoseReferenceSequence" in plan
    if preserve and source is None:
        raise ValueError("A source plan is required to verify dose references")
    expected = reference_metadata(source, int(group.FractionGroupNumber), preserve)
    allowed = set()

    def check(parent, key, value):
        if value is None:
            if key in parent:
                raise ValueError(f"Unexpected {key}")
            return
        if parent.get(key) != value:
            raise ValueError(f"Missing or changed {key}")
        element = parent[key]
        allowed.add(id(element))
        if element.VR == "SQ":
            for record in element.value:
                allowed.update(id(e) for e in record)

    check(plan, "DoseReferenceSequence", expected.definitions or None)
    check(group, "ReferencedDoseReferenceSequence", expected.fraction_links or None)
    for ref in group.ReferencedBeamSequence:
        check(
            ref, "ReferencedDoseReferenceUID", expected.beam_uids.get(int(ref.ReferencedBeamNumber))
        )

    # A matching number at an unrelated location (e.g. a CP) is not a valid link.
    # The original CP coefficients are dose-dependent, even on the same MU grid.
    for e in plan.iterall():
        if e.tag.is_private or e.keyword in (
            "DigitalSignaturesSequence",
            "PrescriptionDescription",
        ):
            raise ValueError(f"Unexpected private or stale dose element {e.tag}")
        if "Dose" in e.keyword and e.keyword not in ("DoseRateSet", "HighDoseTechniqueType"):
            if id(e) not in allowed:
                raise ValueError(f"Unexpected dose element {e.tag}")
    return expected.summary(preserve)
