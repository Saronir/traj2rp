"""Directory-to-RP tests with generated binary logs only."""

import io
import json
import shutil
import sys
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from importlib.util import find_spec
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pydicom
from test_dose_references import with_references

from traj2rp.cli import main
from traj2rp.conversion import convert, match_directory, output_folder, unique_assignment
from traj2rp.demo import generate
from traj2rp.inputs import json_file
from traj2rp.reconstruct_rtplan import digest, save_research_dicom
from traj2rp.workflow import Run, preview


class AssignmentTests(unittest.TestCase):
    def test_resolve_only_forced_choices(self):
        candidates = {5: ["b", "a"], 2: ["a"], 9: ["c", "a", "b"]}
        self.assertEqual(unique_assignment(candidates), {5: "b", 2: "a", 9: "c"})

    def test_ambiguous_or_conflicting(self):
        with self.assertRaisesRegex(ValueError, "unique"):
            unique_assignment({1: ["b", "a"], 2: ["a", "b"]})
        with self.assertRaisesRegex(ValueError, "distinct"):
            unique_assignment({1: ["a"], 2: ["a"]})


@unittest.skipIf(find_spec("pylinac") is None, "binary reader optional in core")
class ConvertTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        cls.fixture = Path(tmp.name)
        generate(cls.fixture)

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.plan = self.root / "original RP.dcm"
        shutil.copyfile(self.fixture / "reference.dcm", self.plan)
        self.logs = self.root / "original logs"
        self.files = {}
        for n in range(1, 5):
            folder = self.logs / "arc" if n == 4 else self.logs
            folder.mkdir(exist_ok=True, parents=True)
            path = folder / f"private name {5 - n}.BIN"
            shutil.copyfile(self.fixture / "logs" / f"beam_{n:04d}.bin", path)
            self.files[n] = path
        (self.logs / "ignored.txt").write_text("unused")
        self.args = ["convert", str(self.plan), str(self.logs)]
        self.flags = ["--confirm-phantom", "--accept-experimental-mapping"]
        self.dest = self.root / "rp-pair"

    def edit_log(self, n, callback):
        data = bytearray(self.files[n].read_bytes())
        callback(np.frombuffer(data, dtype="<f4", offset=1584).reshape(-1, 137, 2))
        self.files[n].write_bytes(data)

    def interactive(self, answer):
        stdout, stderr = io.StringIO(), io.StringIO()
        with (
            redirect_stdout(stdout),
            redirect_stderr(stderr),
            patch.object(sys.stdin, "isatty", return_value=True),
            patch.object(stdout, "isatty", return_value=True),
            patch("builtins.input", return_value=answer) as prompt,
        ):
            code = main(self.args)
        prompt.assert_called_once()
        return code, stdout.getvalue() + stderr.getvalue(), prompt.call_args.args[0]

    def machine(self, *flags):
        with redirect_stdout(io.StringIO()) as stdout, patch("builtins.input") as prompt:
            code = main(["--json", *self.args, *flags])
        prompt.assert_not_called()
        result = json.loads(stdout.getvalue())
        self.assertEqual(code, 0 if result["ok"] else 1)
        return result

    def test_two_positional_arguments_one_review_both_channels(self):
        originals = {p: digest(p) for p in [self.plan, *self.files.values()]}
        code, output, question = self.interactive("y")
        self.assertEqual(code, 0, output)
        self.assertIn("phantom", output)
        self.assertIn("both RPs", question)
        self.assertIn("private name 4.BIN", output)
        self.assertEqual(len(list(self.dest.iterdir())), 3)
        report = json_file(self.dest / "conversion.json")
        for private in ("private name", str(self.root), "PHANTOM_SIM"):
            self.assertNotIn(private, str(report))
        uids = set()
        totals = []
        for kind in ("expected", "actual"):
            row = report["channels"][kind]
            for n, path in self.files.items():
                self.assertEqual(row["sha256"][f"beam_{n}"], originals[path])
            rp = self.dest / f"RP_RESEARCH_TPS_PROXY_{kind}.dcm"
            self.assertEqual(digest(rp), row["output_sha256"])
            self.assertTrue(row["roundtrip"]["numeric_roundtrip_passed"])
            totals.append(row["selected_mu"])
            ds = pydicom.dcmread(rp)
            self.assertEqual(ds.ApprovalStatus, "UNAPPROVED")
            self.assertEqual(ds.PlanIntent, "RESEARCH")
            self.assertEqual(ds.PatientID, "PHANTOM_SIM")
            self.assertEqual(ds.FractionGroupSequence[0].NumberOfFractionsPlanned, 1)
            uids.update([ds.SOPInstanceUID, ds.SeriesInstanceUID])
            # The independently generated parser arrays exercise the old replay path.
            preview(self.fixture / "npz.json", self.root / kind, kind=kind, baseline=rp)
        self.assertNotEqual(*totals)
        self.assertEqual(len(uids), 4)
        self.assertTrue(all(digest(p) == h for p, h in originals.items()))
        self.assertEqual(output_folder(self.plan, None), self.root / "rp-pair-2")

    def test_pair_preserves_links_and_log_metersets_independently(self):
        src = with_references(pydicom.dcmread(self.plan))
        save_research_dicom(src, self.plan)
        before = digest(self.plan)
        kept = self.machine(*self.flags)
        self.assertTrue(kept["ok"], kept)
        self.assertEqual(kept["dose_references"]["references"], 2)
        self.assertEqual(kept["dose_references"]["beam_uid_links"], 3)
        previous = self.machine(*self.flags, "--omit-dose-references")
        self.assertTrue(previous["ok"], previous)
        self.assertEqual(previous["dose_references"]["mode"], "omit")
        for kind in ("actual", "expected"):
            new = pydicom.dcmread(kept[kind + "_rp"])
            old = pydicom.dcmread(previous[kind + "_rp"])
            self.assertNotIn("DoseReferenceSequence", old)
            self.assertEqual(new.BeamSequence, old.BeamSequence)
            self.assertEqual(new.PatientSetupSequence, old.PatientSetupSequence)
            self.assertNotEqual(new.SOPInstanceUID, old.SOPInstanceUID)
            self.assertNotEqual(new.SeriesInstanceUID, old.SeriesInstanceUID)
            refs = new.FractionGroupSequence[0].ReferencedBeamSequence
            self.assertAlmostEqual(sum(float(r.BeamMeterset) for r in refs), kept[kind + "_mu"])
            for ref, orig in zip(refs, src.FractionGroupSequence[0].ReferencedBeamSequence):
                self.assertEqual(
                    ref.get("ReferencedDoseReferenceUID"), orig.get("ReferencedDoseReferenceUID")
                )
                if "ReferencedDoseReferenceUID" in ref:
                    del ref.ReferencedDoseReferenceUID
            del new.FractionGroupSequence[0].ReferencedDoseReferenceSequence
            self.assertEqual(new.FractionGroupSequence, old.FractionGroupSequence)
        self.assertNotEqual(kept["expected_mu"], kept["actual_mu"])
        self.assertEqual(digest(self.plan), before)

    def test_broken_reference_stops_pair(self):
        src = with_references(pydicom.dcmread(self.plan))
        del src.DoseReferenceSequence[0].DoseReferenceUID
        save_research_dicom(src, self.plan)
        self.assertIn("unresolved", self.machine(*self.flags)["error"])
        self.assertFalse(self.dest.exists())

    def test_equal_mu_needs_geometry(self):
        ds = pydicom.dcmread(self.plan)
        refs = ds.FractionGroupSequence[0].ReferencedBeamSequence
        refs[1].BeamMeterset = refs[0].BeamMeterset
        save_research_dicom(ds, self.plan)

        def same_mu(x):
            x[:, 12, :] *= 40 / 42

        self.edit_log(2, same_mu)
        case, _ = match_directory(self.plan, self.logs)
        self.assertEqual(case.logs, self.files)

    def test_wrong_geometry_despite_matching_mu(self):
        def rotate(x):
            x[:, 1, :] += 20

        self.edit_log(1, rotate)
        self.assertIn("gantry", self.machine(*self.flags)["error"])
        self.assertFalse(self.dest.exists())

    def test_missing_extra_or_duplicate_binary(self):
        extra = self.logs / "unexpected.bin"
        shutil.copyfile(self.files[1], extra)
        self.assertIn("5 .bin", self.machine(*self.flags)["error"])
        self.files[2].unlink()
        self.assertIn("Duplicate", self.machine(*self.flags)["error"])
        extra.unlink()
        self.assertIn("3 .bin", self.machine(*self.flags)["error"])
        self.assertFalse(self.dest.exists())

    def test_hold_needs_explicit_review(self):
        def hold(x):
            x[10, 13, 1] = 1

        self.edit_log(2, hold)
        result = self.machine(*self.flags)
        self.assertIn("actual beam 2", result["error"])
        self.assertFalse(self.dest.exists())
        code, output, prompt = self.interactive("no")
        self.assertEqual(code, 1)
        self.assertIn("actual | Beam 2", output)
        self.assertIn("hold findings", output)
        self.assertIn("[y/N]", prompt)
        self.assertFalse(self.dest.exists())
        code, output, _ = self.interactive("yes")
        self.assertEqual(code, 0, output)
        report = json_file(self.dest / "conversion.json")
        self.assertTrue(report["channels"]["actual"]["hold_acknowledged"])
        self.assertFalse(report["channels"]["expected"]["hold_acknowledged"])

    def test_json_never_assumes_confirmation(self):
        self.assertIn("interactive", self.machine()["error"])
        self.assertFalse(self.dest.exists())
        result = self.machine(*self.flags, "--out", str(self.root / "alternative"))
        self.assertTrue(result["ok"])
        for key in ("actual_rp", "expected_rp", "report"):
            self.assertTrue(Path(result[key]).is_file())

    def test_changed_inputs_during_confirmation(self):
        def change(*_):
            self.files[3].write_bytes(b"changed during review")
            return True

        with self.assertRaisesRegex(ValueError, "changed during review"):
            convert(self.plan, self.logs, review=change)
        self.assertFalse(self.dest.exists())

    def test_second_writer_failure_leaves_no_partial_pair(self):
        original = Run.write_rp

        def fail_actual(run, stage, **kwargs):
            if run.review["kind"] == "actual":
                self.assertTrue((stage / "RP_RESEARCH_TPS_PROXY_expected.dcm").is_file())
                raise ValueError("simulated writer failure")
            return original(run, stage, **kwargs)

        with patch.object(Run, "write_rp", fail_actual):
            self.assertIn("simulated writer failure", self.machine(*self.flags)["error"])
        self.assertFalse(self.dest.exists())
        self.assertFalse(list(self.root.glob(".traj2rp-*")))

    def test_no_overwrite(self):
        self.dest.mkdir()
        (self.dest / "keep").write_text("existing")
        self.assertIn("exists", self.machine(*self.flags, "--out", str(self.dest))["error"])
        self.assertEqual((self.dest / "keep").read_text(), "existing")
