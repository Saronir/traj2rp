"""Black-box workflows plus regression checks for review, identity and export failures."""

import io
import shutil
import struct
import subprocess
import sys
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from importlib.util import find_spec
from pathlib import Path

import numpy as np
import pydicom
from pydicom.uid import generate_uid

from traj2rp.association import _raw_sequences, match_proxy
from traj2rp.cli import main
from traj2rp.demo import generate
from traj2rp.inputs import dump, init_case, json_file, parse_case, read_trajectory
from traj2rp.reconstruct_rtplan import digest, load_npz, save_research_dicom
from traj2rp.workflow import build, export, preview, publication


class CaseTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        t = tempfile.TemporaryDirectory()
        cls.addClassCleanup(t.cleanup)
        cls.fixture = Path(t.name)
        generate(cls.fixture)
        review = cls.fixture / "checked"
        job = cls.fixture / "npz.json"
        preview(job, review)
        export(job, review, cls.fixture / "output", confirm_phantom=True, accept_mapping=True)

    def setUp(self):
        t = tempfile.TemporaryDirectory()
        self.addCleanup(t.cleanup)
        self.root = Path(t.name) / "with spaces"
        shutil.copytree(self.fixture, self.root)
        self.reference = self.root / "reference.dcm"
        self.job = self.root / "npz.json"
        self.review = self.root / "checked"
        self.base = self.root / "output" / "RP_RESEARCH_TPS_PROXY_expected.dcm"
        self.dest = self.root / "new result"
        self.log = self.root / "logs" / "beam_0001" / "trajectory.npz"
        self.summary = self.log.with_name("summary.json")
        self.binary = self.root / "logs" / "beam_0001.bin"

    def write(self, **opts):
        return export(
            self.job, self.review, self.dest, confirm_phantom=True, accept_mapping=True, **opts
        )

    def test_installed_cli_from_different_folder(self):
        import json
        import os

        env = os.environ.copy()
        if "PYTHONPATH" in env:
            env["PYTHONPATH"] = os.pathsep.join(
                str(Path(t).resolve()) for t in env["PYTHONPATH"].split(os.pathsep)
            )
        r = subprocess.run(
            [
                sys.executable,
                "-m",
                "traj2rp",
                "--json",
                "preview",
                str(self.job),
                "--out",
                str(self.dest),
            ],
            cwd=self.root.parent,
            env=env,
            check=True,
            capture_output=True,
            text=True,
        )
        res = json.loads(r.stdout)
        self.assertTrue(res["ok"])
        self.assertFalse(res["dicom_written"])
        self.assertFalse(list(self.dest.rglob("*.dcm")))
        self.assertNotIn("PHANTOM_SIM", str(json_file(self.dest / "review.json")))

    def test_binary_import_and_replay(self):
        if find_spec("pylinac") is None:
            with self.assertRaisesRegex(ValueError, "logs environment"):
                read_trajectory(self.binary)
            self.skipTest("pylinac optional in core")
        a, m = read_trajectory(self.binary)
        b, _ = read_trajectory(self.log)
        for k, v in b.items():
            np.testing.assert_allclose(a[k], v, rtol=0, atol=1e-12)
        self.assertEqual(m["snapshot_count"], 121)
        preview(self.root / "bin.json", self.dest, baseline=self.base)
        result = json_file(self.dest / "replay.json")
        self.assertEqual(result["comparison"]["total_control_points"], 102)
        self.assertFalse(list(self.dest.rglob("*.dcm")))

    def test_init_paths_and_no_clobber(self):
        init_case(self.reference, self.dest)
        self.assertEqual(parse_case(self.dest).logs[1], self.binary)
        with self.assertRaises(FileExistsError):
            init_case(self.reference, self.dest)

    def test_export_safe_context_and_readback(self):
        src = pydicom.dcmread(self.reference)
        rp = pydicom.dcmread(self.base)
        self.assertEqual(rp.ApprovalStatus, "UNAPPROVED")
        self.assertEqual(rp.PlanIntent, "RESEARCH")
        self.assertEqual(rp.PatientID, src.PatientID)
        self.assertEqual(rp.ReferencedStructureSetSequence, src.ReferencedStructureSetSequence)
        self.assertNotEqual(rp.SOPInstanceUID, src.SOPInstanceUID)
        self.assertNotEqual(rp.SeriesInstanceUID, src.SeriesInstanceUID)
        self.assertEqual(rp.FractionGroupSequence[0].NumberOfFractionsPlanned, 1)
        self.assertEqual(src.FractionGroupSequence[0].NumberOfFractionsPlanned, 10)
        self.assertTrue(
            json_file(self.base.parent / "export.json")["roundtrip"]["numeric_roundtrip_passed"]
        )

    def test_raw_and_proxy_distinct(self):
        report = preview(self.job, self.dest, grid="full")
        self.assertEqual(report["output_cp"], 532)
        r = export(
            self.job, self.dest, self.root / "fullout", confirm_phantom=True, accept_mapping=True
        )
        self.assertEqual(r["roundtrip"]["total_control_points"], 532)
        self.assertIn("FULL", r["output"])

    def test_actual_preserves_distinct_mu(self):
        r = preview(self.job, self.dest, kind="actual")
        self.assertNotEqual(r["selected_mu"], json_file(self.review / "review.json")["selected_mu"])
        rp = export(
            self.job, self.dest, self.root / "actual", confirm_phantom=True, accept_mapping=True
        )
        self.assertEqual(
            pydicom.dcmread(self.root / "actual" / rp["output"]).RTPlanLabel, "LOG_A_TPS_PROXY"
        )

    def test_missing_beam(self):
        job = json_file(self.job)
        job["beams"].pop()
        self.job.write_text(dump(job))
        with self.assertRaisesRegex(ValueError, "cover"):
            preview(self.job, self.dest)
        self.assertFalse(self.dest.exists())

    def test_duplicate_path_or_number(self):
        job = json_file(self.job)
        for key in ("trajectory", "beam_number"):
            broken = json_file(self.job)
            broken["beams"][2][key] = job["beams"][1][key]
            p = self.root / "dup.json"
            p.write_text(dump(broken))
            with self.assertRaisesRegex(ValueError, "[Dd]uplicate"):
                parse_case(p)

    def test_duplicate_bytes(self):
        self.binary.with_name("beam_0002.bin").write_bytes(self.binary.read_bytes())
        b = self.root / "logs" / "beam_0002" / "trajectory.npz"
        shutil.copyfile(self.log, b)
        with self.assertRaisesRegex(ValueError, "Duplicate trajectory"):
            build(self.job)

    def test_bad_metadata(self):
        h = json_file(self.summary)
        for k, v in (
            ("log_version", 4),
            ("subbeam_count", 2),
            ("axis_scale_code", 2),
            ("truncated", True),
            ("axis_enum", None),
            ("samples_per_axis", [1]),
            ("mlc_model_code", 2),
            ("expected_mu_end", 1),
            ("sampling_interval_ms", 10),
        ):
            with self.subTest(k=k):
                self.summary.write_text(dump({**h, k: v}))
                with self.assertRaises(ValueError):
                    read_trajectory(self.log)
        self.summary.unlink()
        with self.assertRaisesRegex(ValueError, "sibling summary.json"):
            parse_case(self.job)

    def test_invalid_binary_header_and_truncation(self):
        raw = self.binary.read_bytes()
        for bad in (
            b"VOSTL",
            raw[:-50],
            raw[:180] + struct.pack("<i", 1) + raw[184:],
            raw[:32] + struct.pack("<i", 2048) + raw[36:],
        ):
            self.binary.write_bytes(bad)
            with self.assertRaises(ValueError):
                read_trajectory(self.binary)

    def test_modified_input_invalidates_review(self):
        self.job.write_text(self.job.read_text() + "\n")
        with self.assertRaisesRegex(ValueError, "changed"):
            self.write()
        self.assertFalse(self.dest.exists())

    def test_modified_review_artifact_rejected(self):
        p = self.review / "full" / "beam_0002" / "mapped_trajectory.npz"
        p.write_bytes(p.read_bytes() + b"extra")
        with self.assertRaisesRegex(ValueError, "artifacts changed"):
            self.write()
        self.assertFalse(self.dest.exists())

    def test_explicit_export_only(self):
        for options in ({}, {"confirm_phantom": True}, {"accept_mapping": True}):
            with self.assertRaisesRegex(ValueError, "requires"):
                export(self.job, self.review, self.dest, **options)
        self.assertFalse(self.dest.exists())

    def test_hold_guard_and_negative_gap_reporting(self):
        a = load_npz(self.log)
        a["beam_hold_actual"][5] = 1
        a["mlc_actual_mm"][:, 0] = -a["mlc_actual_mm"][:, 60] - 0.005
        np.savez_compressed(self.log, **a)
        self.review = self.root / "recalculated"
        report = preview(self.job, self.review, kind="actual")
        self.assertGreater(report["positive_mu_touching_nonzero_hold"], 0)
        self.assertTrue(any("negative MLC" in msg for msg in report["findings"]))
        with self.assertRaisesRegex(ValueError, "hold"):
            self.write()
        self.assertFalse(self.dest.exists())
        self.assertFalse(list(self.root.glob(".traj2rp-*")))
        result = self.write(acknowledge_hold=True)
        self.assertTrue(result["hold_acknowledged"])
        self.assertAlmostEqual(
            result["roundtrip"]["beams"]["1"]["minimum_leaf_gap_mm"], -0.005, places=6
        )

    def test_replay_wrong_baseline_detected(self):
        rp = pydicom.dcmread(self.base)
        rp.BeamSequence[0].ControlPointSequence[3].GantryAngle += 0.01
        save_research_dicom(rp, self.base)
        with self.assertRaisesRegex(ValueError, "gantry_deg"):
            preview(self.job, self.dest, baseline=self.base)
        self.assertFalse(self.dest.exists())

    def test_replay_wrong_identity(self):
        rp = pydicom.dcmread(self.base)
        rp.PatientID = "DIFFERENT"
        save_research_dicom(rp, self.base)
        with self.assertRaisesRegex(ValueError, "PatientID"):
            preview(self.job, self.dest, baseline=self.base)

    def test_match_legacy_no_geometry_changes(self):
        rp = pydicom.dcmread(self.base)
        rp.PatientID = "BEFORE"
        rp.StudyInstanceUID = generate_uid()
        rp.FrameOfReferenceUID = generate_uid()
        rp.ReferencedStructureSetSequence[0].ReferencedSOPInstanceUID = generate_uid()
        del rp.PlanIntent
        save_research_dicom(rp, self.base)
        before = digest(self.base)
        with publication(self.dest) as stage:
            r = match_proxy(self.base, self.reference, stage)
        path = self.dest / r["output"]
        after = pydicom.dcmread(path)
        self.assertEqual(after.PatientID, "PHANTOM_SIM")
        self.assertNotEqual(after.SOPInstanceUID, rp.SOPInstanceUID)
        self.assertEqual(_raw_sequences(self.base), _raw_sequences(path))
        self.assertEqual(digest(self.base), before)
        self.assertFalse(r["log_replay"])

    def test_match_isocenter_rejected(self):
        d = pydicom.dcmread(self.reference)
        d.BeamSequence[0].ControlPointSequence[0].IsocenterPosition[0] = 1
        save_research_dicom(d, self.reference)
        with self.assertRaisesRegex(ValueError, "isocenter"):
            with publication(self.dest) as stage:
                match_proxy(self.base, self.reference, stage)
        self.assertFalse(self.dest.exists())

    def test_no_approved_plan_reassignment(self):
        rp = pydicom.dcmread(self.base)
        rp.ApprovalStatus = "APPROVED"
        save_research_dicom(rp, self.base)
        with self.assertRaisesRegex(ValueError, "unapproved"):
            with publication(self.dest) as stage:
                match_proxy(self.base, self.reference, stage)
        self.assertFalse(self.dest.exists())

    def test_inconsistent_context_and_cli_failure(self):
        rp = pydicom.dcmread(self.reference)
        del rp.ReferencedStructureSetSequence
        save_research_dicom(rp, self.reference)
        with redirect_stdout(io.StringIO()) as stdout, redirect_stderr(io.StringIO()):
            code = main(["--json", "init", str(self.reference), "--out", str(self.dest)])
        self.assertIn("RTSTRUCT", stdout.getvalue())
        self.assertEqual(code, 1)
        self.assertFalse(self.dest.exists())

    def test_no_clinical_reference(self):
        d = pydicom.dcmread(self.reference)
        d.PlanIntent = "CURATIVE"
        save_research_dicom(d, self.reference)
        with self.assertRaisesRegex(ValueError, "phantom"):
            preview(self.job, self.dest)
        self.assertFalse(self.dest.exists())

    def test_report_has_no_plan_ids_or_paths(self):
        d = pydicom.dcmread(self.reference)
        result = (self.review / "review.json").read_text() + (
            self.review / "full" / "full_reconstruction_summary.json"
        ).read_text()
        for data in [
            d.PatientID,
            str(d.PatientName),
            d.SOPInstanceUID,
            d.StudyInstanceUID,
            d.FrameOfReferenceUID,
            str(self.job),
        ]:
            self.assertNotIn(data, result)

    def test_duplicate_json_key(self):
        self.job.write_text('{"schema":"a","schema":"b"}')
        with self.assertRaisesRegex(ValueError, "Duplicate JSON"):
            parse_case(self.job)

    def test_bad_doserate_in_baseline(self):
        d = pydicom.dcmread(self.base)
        d.BeamSequence[0].ControlPointSequence[0].DoseRateSet = 600
        save_research_dicom(d, self.base)
        with self.assertRaisesRegex(ValueError, "dose-rate"):
            preview(self.job, self.dest, baseline=self.base)

    def test_output_exists(self):
        self.dest.mkdir()
        (self.dest / "keep").write_text("intact")
        with self.assertRaisesRegex(ValueError, "exists"):
            preview(self.job, self.dest)
        self.assertEqual((self.dest / "keep").read_text(), "intact")
