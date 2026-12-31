"""Reference metadata is independent of trajectory sampling and dose calculation."""

import json
import tempfile
import unittest
from copy import deepcopy
from pathlib import Path

from pydicom import dcmread
from pydicom.uid import generate_uid

from traj2rp.demo import generate
from traj2rp.dose_references import reference_metadata, validate_references
from traj2rp.inputs import json_file
from traj2rp.reconstruct_rtplan import digest, item, save_research_dicom
from traj2rp.workflow import export, preview


def with_references(plan):
    """Include a coordinate OAR like the phantom RP and a target ROI for another beam."""
    a, b = generate_uid(), generate_uid()
    point = item(
        DoseReferenceNumber=8,
        DoseReferenceStructureType="COORDINATES",
        DoseReferencePointCoordinates=[1.75, 2.0, -3.0],
        DoseReferenceUID=a,
        DoseReferenceDescription="LOCAL_POINT",
        DoseReferenceType="ORGAN_AT_RISK",
        DeliveryMaximumDose=50,
        OrganAtRiskMaximumDose=42,
        NominalPriorDose=7,
    )
    point.add_new((0x7777, 0x0010), "LO", "PRIVATE")
    volume = item(
        DoseReferenceNumber=3,
        DoseReferenceStructureType="VOLUME",
        ReferencedROINumber=22,
        DoseReferenceType="TARGET",
        DoseReferenceUID=b,
        TargetPrescriptionDose=40,
        TargetMinimumDose=36,
        TargetMaximumDose=44,
    )
    plan.DoseReferenceSequence = [point, volume]
    plan.PrescriptionDescription = "OLD COURSE"
    group = plan.FractionGroupSequence[0]
    group.ReferencedDoseReferenceSequence = [
        item(ReferencedDoseReferenceNumber=3, TargetPrescriptionDose=40),
        item(ReferencedDoseReferenceNumber=8, OrganAtRiskMaximumDose=42),
    ]
    for beam in group.ReferencedBeamSequence:
        beam.BeamDose = 1.75
        beam.BeamDoseType = "PHYSICAL"
        beam.AlternateBeamDose = 1.25
        beam.AlternateBeamDoseType = "EFFECTIVE"
        if beam.ReferencedBeamNumber in (1, 3):
            beam.ReferencedDoseReferenceUID = a
            beam.BeamDoseSpecificationPoint = point.DoseReferencePointCoordinates
        elif beam.ReferencedBeamNumber == 2:
            beam.ReferencedDoseReferenceUID = b
    for cp in plan.BeamSequence[0].ControlPointSequence:
        cp.ReferencedDoseReferenceSequence = [
            item(ReferencedDoseReferenceNumber=8, CumulativeDoseReferenceCoefficient=0.12)
        ]
    return plan


class ReferenceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        cls.root = Path(tmp.name)
        generate(cls.root)
        cls.original = cls.root / "reference.dcm"
        save_research_dicom(with_references(dcmread(cls.original)), cls.original)
        cls.job = cls.root / "npz.json"

    def setUp(self):
        self.plan = dcmread(self.original)
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name)

    def write(self, grid="proxy", keep=True):
        review, output = self.work / "review", self.work / "out"
        before = digest(self.original)
        preview(self.job, review, grid=grid, preserve_dose_references=keep)
        report = export(self.job, review, output, confirm_phantom=True, accept_mapping=True)
        self.assertEqual(before, digest(self.original))
        self.assertEqual(report["dose_references"], report["roundtrip"]["dose_references"])
        self.assertNotIn("LOCAL_POINT", json.dumps(report))
        self.assertNotIn(self.plan.DoseReferenceSequence[0].DoseReferenceUID, json.dumps(report))
        return dcmread(output / report["output"])

    def test_reference_identity_and_location_only(self):
        out = self.write()
        point, target = out.DoseReferenceSequence
        self.assertEqual(point.DoseReferenceType, "ORGAN_AT_RISK")
        self.assertEqual(point.DoseReferenceDescription, "LOCAL_POINT")
        self.assertEqual(list(point.DoseReferencePointCoordinates), [1.75, 2.0, -3.0])
        self.assertEqual(target.ReferencedROINumber, 22)
        self.assertEqual(target.DoseReferenceType, "TARGET")
        group = out.FractionGroupSequence[0]
        self.assertEqual(group.NumberOfFractionsPlanned, 1)
        self.assertEqual(
            [r.ReferencedDoseReferenceNumber for r in group.ReferencedDoseReferenceSequence], [3, 8]
        )
        self.assertTrue(all(len(r) == 1 for r in group.ReferencedDoseReferenceSequence))
        expected = [point.DoseReferenceUID, target.DoseReferenceUID, point.DoseReferenceUID, None]
        self.assertEqual(
            [r.get("ReferencedDoseReferenceUID") for r in group.ReferencedBeamSequence], expected
        )
        excluded = {
            "PrescriptionDescription",
            "TargetPrescriptionDose",
            "DeliveryMaximumDose",
            "TargetMinimumDose",
            "TargetMaximumDose",
            "NominalPriorDose",
            "OrganAtRiskMaximumDose",
            "BeamDose",
            "AlternateBeamDose",
            "BeamDoseType",
            "AlternateBeamDoseType",
            "BeamDoseSpecificationPoint",
            "CumulativeDoseReferenceCoefficient",
            "ReferencedDoseSequence",
        }
        self.assertFalse(any(e.tag.is_private or e.keyword in excluded for e in out.iterall()))
        self.assertFalse(
            any(
                "ReferencedDoseReferenceSequence" in cp
                for b in out.BeamSequence
                for cp in b.ControlPointSequence
            )
        )

    def test_full_grid_has_no_dose_coefficients(self):
        out = self.write(grid="full")
        self.assertEqual(len(out.DoseReferenceSequence), 2)
        self.assertFalse(
            any(e.keyword == "CumulativeDoseReferenceCoefficient" for e in out.iterall())
        )

    def test_omit_and_replay_legacy_baseline(self):
        out = self.write(keep=False)
        self.assertFalse(any("DoseReference" in e.keyword for e in out.iterall()))
        baseline = next((self.work / "out").glob("*.dcm"))
        review = preview(self.job, self.work / "replay", baseline=baseline)
        self.assertEqual(review["dose_references"]["references"], 2)
        replay = json_file(self.work / "replay" / "replay.json")
        self.assertEqual(replay["comparison"]["dose_references"]["mode"], "omit")
        with self.assertRaisesRegex(ValueError, "DoseReferenceSequence"):
            validate_references(out, self.plan, True)

    def test_invalid_and_ambiguous_definitions(self):
        for key, value in (
            ("DoseReferenceStructureType", "UNKNOWN"),
            ("DoseReferenceType", ""),
            ("DoseReferenceNumber", 3),
            ("DoseReferenceUID", self.plan.DoseReferenceSequence[1].DoseReferenceUID),
            ("DoseReferencePointCoordinates", [1.0, 2.0]),
        ):
            with self.subTest(key=key):
                source = dcmread(self.original)
                setattr(source.DoseReferenceSequence[0], key, value)
                with self.assertRaises(ValueError):
                    reference_metadata(source, 1)
        del self.plan.DoseReferenceSequence[1].ReferencedROINumber
        with self.assertRaisesRegex(ValueError, "ReferencedROINumber"):
            reference_metadata(self.plan, 1)

    def test_link_resolution_and_group_selection(self):
        group = self.plan.FractionGroupSequence[0]
        other = deepcopy(group)
        other.FractionGroupNumber = 7
        other.ReferencedBeamSequence[0].ReferencedDoseReferenceUID = generate_uid()
        self.plan.FractionGroupSequence.append(other)
        self.assertEqual(len(reference_metadata(self.plan, 1).beam_uids), 3)
        with self.assertRaisesRegex(ValueError, "Beam 1"):
            reference_metadata(self.plan, 7)
        group.ReferencedDoseReferenceSequence[0].ReferencedDoseReferenceNumber = 999
        with self.assertRaisesRegex(ValueError, "ReferencedDoseReferenceNumber"):
            reference_metadata(self.plan, 1)

    def test_never_infer_links_or_mutate_source(self):
        self.plan.DoseReferenceSequence.append(
            item(
                DoseReferenceNumber=10,
                DoseReferenceStructureType="SITE",
                DoseReferenceType="TARGET",
            )
        )
        group = self.plan.FractionGroupSequence[0]
        group.ReferencedBeamSequence = list(reversed(group.ReferencedBeamSequence))
        records = reference_metadata(self.plan, 1)
        self.assertNotIn(4, records.beam_uids)
        self.assertEqual(records.beam_uids[2], self.plan.DoseReferenceSequence[1].DoseReferenceUID)
        self.assertNotIn("DoseReferenceUID", records.definitions[-1])
        records.definitions[0].DoseReferencePointCoordinates[0] = 6.0
        self.assertEqual(self.plan.DoseReferenceSequence[0].DoseReferencePointCoordinates[0], 1.75)

    def test_reject_tampered_or_misplaced_data(self):
        output = self.write()
        for change in (
            lambda d: setattr(d.DoseReferenceSequence[0], "OrganAtRiskMaximumDose", 1),
            lambda d: setattr(d.DoseReferenceSequence[0], "DoseReferenceType", "TARGET"),
            lambda d: setattr(d.FractionGroupSequence[0].ReferencedBeamSequence[0], "BeamDose", 1),
            lambda d: delattr(
                d.FractionGroupSequence[0].ReferencedBeamSequence[1], "ReferencedDoseReferenceUID"
            ),
            lambda d: setattr(
                d.BeamSequence[0].ControlPointSequence[0],
                "ReferencedDoseReferenceSequence",
                [item(ReferencedDoseReferenceNumber=3)],
            ),
            lambda d: setattr(
                d.BeamSequence[1],
                "ReferencedDoseReferenceUID",
                d.DoseReferenceSequence[0].DoseReferenceUID,
            ),
            lambda d: setattr(d, "ReferencedDoseSequence", []),
        ):
            with self.subTest(change=change):
                out = dcmread(output.filename)
                change(out)
                with self.assertRaises(ValueError):
                    validate_references(out, self.plan, True)
