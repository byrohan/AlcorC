"""Offline regression tests. Reference numbers only enter after the analysis runs."""
from pathlib import Path
from tempfile import TemporaryDirectory
import socket
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd

from alcor.astrometry import solve
from alcor.dynamics import kepler
from alcor.models import invert
from reproduce import run


class Recovery(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        cls.out = Path(tmp.name)
        with patch.object(socket.socket, "connect", side_effect=AssertionError("Network access")):
            cls.r = run(cls.out)

    def test_selection(self):
        pair = self.r["search"]
        self.assertEqual(pair["counts"], dict(census=301151, nearby=301151, reliable=4662,
                         no_dr3_parallax=111, no_simbad=3, bright=6311))
        self.assertEqual(pair["source_id"], "1565090038328509696")
        self.assertEqual(pair["nearest_bright_id"], "1565090003967879424")
        self.assertTrue(pair["also_in_gbms"])
        self.assertAlmostEqual(pair["separation_arcsec"], 32.83269, places=4)
        self.assertAlmostEqual(pair["projected_au"], 807.35, delta=.1)
        self.assertLess(abs(pair["difference_sigma"]), .5)
        d = pd.read_csv(self.out/"shortlist.csv")
        self.assertGreater(d.sep_arcsec.iloc[1], 2400)

    def test_epoch_fit(self):
        a = self.r["astrometry"]
        self.assertEqual((a["input_ccds"], a["used_ccds"]), (596, 595))
        np.testing.assert_allclose([a["parallax_mas"], a["formal_error_mas"],
            a["transit_bootstrap_mas"], *a["pm_mas_yr"]],
            [40.608065, .177148, .218220, 114.536895, -11.594170], atol=2e-5)
        np.testing.assert_allclose([x["parallax_mas"] for x in a["split_fits"].values()],
                                   [40.534, 40.808, 40.625, 40.612], atol=.001)
        self.assertAlmostEqual(a["photometry"]["robust_scatter_mag"], .01916, places=5)

    def test_images_and_motion(self):
        mags = self.r["infrared"]["magnitudes"]
        np.testing.assert_allclose([mags[b] for b in "jhk"],
                                   [13.94410, 13.19907, 12.79021], atol=.0001)
        g = self.r["ground"]
        np.testing.assert_allclose(g["early"]["pm_mas_yr"], [115.104, -15.160], atol=.002)
        np.testing.assert_allclose(g["ukirt"]["pm_mas_yr"], [120.324, -11.953], atol=.002)
        np.testing.assert_allclose(g["with_ukirt"]["pm_mas_yr"], [118.229, .103], atol=.002)
        self.assertAlmostEqual(g["ukirt_2023_radial_offset_mas"], 100.4, delta=1.)

    def test_templates(self):
        s = self.r["spectrum"]
        self.assertEqual(s["n_templates"], 72)
        self.assertEqual(s["best_name"], "2MASSW J1155395-372735")
        self.assertEqual(s["window_winners"], ["L2"])
        self.assertEqual(s["additive_best"], "L2")
        self.assertAlmostEqual(s["subtype"], 11.76467, places=4)
        self.assertAlmostEqual(s["rms_M9_L4"], .65484, places=4)
        self.assertAlmostEqual(s["best_score"], 71.7642, places=2)
        self.assertGreater(s["best_M_reddened"], 398)

    def test_model_ranges(self):
        m = self.r["models"]
        np.testing.assert_allclose(m["nominal_msun"], [.048793, .062978], atol=.00001)
        self.assertAlmostEqual(m["by_age_msun"][625]["max"], .071927, places=5)
        self.assertAlmostEqual(m["mko_subtypes"]["J-K"], 11.4, delta=.05)
        self.assertEqual(len(pd.read_csv(self.out/"masses.csv")), 108)

    def test_speeds(self):
        d = self.r["dynamics"]
        self.assertLess(max(d["long_baseline_speeds_kms"].values()), d["escape_ceiling_kms"])
        self.assertGreater(d["gaia_only_kms"], d["escape_ceiling_kms"])
        for prior, expected in (("thermal", .846), ("uniform", .945)):
            x = d["simulations"][prior]
            self.assertGreater(x["retained"], 30000)
            self.assertAlmostEqual(x["vt_kms_p16_p50_p84"][1], expected, delta=.025)

    def test_rendered_outputs(self):
        for name in ["Alcor-C.png", "checks.png"]:
            self.assertTrue((self.out/name).read_bytes().startswith(b"\x89PNG"))


class NumericalChecks(unittest.TestCase):
    def test_measurements_drive_fit(self):
        rng = np.random.default_rng(435)
        design = rng.normal(size=(500, 5))
        truth = np.array([.001, -.003, -21, 34, 16.73])
        recovered = solve(design, design @ truth, rng.uniform(1, 3, len(design)))[0]
        np.testing.assert_allclose(recovered, truth, atol=1e-10)

    def test_out_of_range_mass(self):
        with self.assertRaises(ValueError):
            invert(np.array([.04, .05]), np.array([1200, 1400]), 2300)

    def test_eccentric_orbits(self):
        m = np.array([.00001, .25, 3., 6.28])
        e = np.array([.99999, .5, .1, .9999])
        E = kepler(m, e)
        np.testing.assert_allclose(E - e*np.sin(E), m, atol=1e-12)
