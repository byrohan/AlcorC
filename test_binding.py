"""Additional checks on the A/B correction and the limits on C."""
import socket
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np
from alcor.binding_plot import envelope
from orbit_check import run


class Binding(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        with patch.object(socket.socket, "connect", side_effect=AssertionError("Unexpected network")):
            cls.r = run(Path(tmp.name))

    def test_acceleration(self):
        a, c = self.r["primary"], self.r["candidate"]
        self.assertEqual((a["n"],a["n_kept"],a["transits"]), (720,716,82))
        np.testing.assert_allclose(a["acceleration_masyr2"], [-.506,-1.153], atol=.003)
        self.assertTrue((np.array(a["opposite_scan_fits"]) < 0).all())
        self.assertLess(a["held_out_median_abs_error_mas"]["7"],
                        .65*a["held_out_median_abs_error_mas"]["5"])
        self.assertTrue((abs(c["acceleration_masyr2"]) < 2*c["transit_errors"]).all())
        self.assertLess(self.r["relative_outer_accel_cap_masyr2"], .006)

    def test_orbits(self):
        self.assertFalse(self.r["uncorrected"]["possible_at_zero_depth"])
        self.assertIsNone(self.r["candidate_rv_kms"])
        self.assertGreater(self.r["catalog_depth_error_au"], 20000)
        np.testing.assert_allclose(self.r["hip_to_dr4_chord"], [117.17,-22.824], atol=.01)
        self.assertEqual(len(self.r["models"]), 7)
        for m in self.r["models"].values():
            self.assertLess(m["inner_specific_energy"], 0)
            self.assertTrue(m["outer_with_fitted_mass"]["possible_at_zero_depth"])
            self.assertLess(m["outer"]["transverse_kms"], 1.35)
            np.testing.assert_allclose(m["pm_ab"]+m["a_reflex_pm"],self.r["primary"]["pm_masyr"])
        self.assertGreater(self.r["models"]["published"]["score"], 80)

    def test_boundary(self):
        for row in self.r["models"].values():
            q = row["outer"]
            self.assertAlmostEqual(envelope(q, 0.), q["rv_ceiling_kms"], places=8)
            z = q["depth_ceiling_au"]
            self.assertGreater(envelope(q, .99*z), 0.)
            self.assertEqual(envelope(q, 1.01*z), 0.)
            self.assertTrue((np.diff(envelope(q, np.arange(0,3600,10))) <= 0).all())
