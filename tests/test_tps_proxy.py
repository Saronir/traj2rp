import tempfile
import unittest
from pathlib import Path

import numpy as np
from test_full_plan import multi_fixture

from traj2rp.inputs import PROFILE
from traj2rp.parse_rtplan import read_beam
from traj2rp.reconstruct_tps_proxy import proxy_beam


class TestTPSProxy(unittest.TestCase):
    def setUp(self):
        from traj2rp.coordinate_transform import read_profile
        from traj2rp.reconstruct_full_plan import prepare_full

        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.source, paths, _, _ = multi_fixture(Path(temp.name))
        self.maps = prepare_full(self.source, 1, paths, read_profile(PROFILE))[3]

    def mapped(self):
        return self.maps[1]

    def test_startup_and_final_plateau_cw_cc(self):
        # Synthetic wrapped arcs with a reverse start and a tiny opposing
        # first irradiating interval, as observed in the rejected plan.
        plan, _ = read_beam(self.source, 1, 1)
        m = self.mapped()
        original_n = len(m["snapshot"])
        for sign in (1, -1):
            p = dict(plan)
            p["gantry_deg"] = (359 + sign * np.array([0.0, 20.0, 40.0, 60.0])) % 360
            p["gantry_direction"] = np.array(["CW" if sign == 1 else "CC"] * 3 + ["NONE"])
            q = {
                k: v[np.minimum(np.arange(9), original_n - 1)].copy()
                if v.ndim and v.shape[0] == original_n
                else v.copy()
                for k, v in m.items()
            }
            q["snapshot"] = np.arange(9)
            q["cumulative_mu_expected"] = np.array([0, 0, 0, 0.001, 20, 40, 60, 60, 60.0])
            q["gantry_deg_expected"] = (
                359 + sign * np.array([0.0, 0.01, 0.01, 0.0, 20, 40, 60, 60.02, 60.02])
            ) % 360
            result, report = proxy_beam(p, q, "expected")
            self.assertEqual(report["start_raw_index"], 2)
            self.assertEqual(report["end_raw_index"], 6)
            self.assertEqual(report["raw_opposite_direction_positive_mu_intervals"], 1)
            self.assertAlmostEqual(report["raw_opposite_direction_positive_mu"], 0.001)
            self.assertAlmostEqual(result["cumulative_mu_expected"][-1], 60)
            self.assertEqual(len(result["snapshot"]), 4)

    def test_reject_reversed_proxy_and_ambiguous_interior_plateau(self):
        plan, _ = read_beam(self.source, 1, 1)
        m = self.mapped()
        m["gantry_deg_expected"][3] = (float(m["gantry_deg_expected"][0]) - 1) % 360
        with self.assertRaisesRegex(ValueError, "stationary/opposite"):
            proxy_beam(plan, m, "expected")
        m = self.mapped()
        m["cumulative_mu_expected"][1:3] = (
            m["cumulative_mu_expected"][-1] * plan["normalized_meterset"][1]
        )
        # ensure the first target is exactly on an internal plateau
        with self.assertRaisesRegex(ValueError, "Ambiguous interior"):
            proxy_beam(plan, m, "expected")
