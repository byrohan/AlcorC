"""Regression and physical consistency tests for the new follow-up."""
import socket
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np
import pandas as pd

from alcor.dynamics import K
from confirmation_check import run


class Confirmation(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        cls.out = Path(tmp.name)
        with patch.object(socket.socket, "connect", side_effect=AssertionError("Unexpected network")):
            cls.r = run(cls.out)

    def test_field_registration(self):
        controls = pd.read_csv(self.out/"controls.csv")
        self.assertFalse(controls.source_id.isin([1565090003967879424,1565090038328509696]).any())
        self.assertFalse(controls.objID.isin([1687408390,855868628,523873706,173992013075297044]).any())
        for key in ["source_id","objID"]:
            self.assertFalse(controls.duplicated(["survey","image",key]).any())
        d = pd.read_csv(self.out/"registration.csv")
        uk = d[d.survey=="UKIRT"]
        self.assertEqual(len(d),26)
        self.assertEqual(uk.n.tolist(),[44,41,44])
        self.assertTrue(uk.nearest_is_target.eq(True).all())
        self.assertTrue((uk.next_arcsec>3.8).all())
        np.testing.assert_allclose(uk.corrected_mas,[12.86,17.05,13.04],atol=.02)
        for k in ["corrected_mas","corrected_200_mas","corrected_300_mas"]:
            self.assertTrue((uk[k]<18).all())
        self.assertGreater(self.r["ground"]["ps1_median_mas"],100)

    def test_motion_and_glare(self):
        g = self.r["ground"]
        self.assertEqual(g["repeat_stars"],38)
        self.assertEqual(g["residual_dof"],1)
        np.testing.assert_allclose(g["pm_free_masyr"],[115.006,-11.105],atol=.01)
        x = np.linalg.norm(self.r["primary_rv"]["ukirt_minus_c_motion_mas"][-1])
        self.assertAlmostEqual(x,21.55,places=2)
        self.assertLess(x,g["displacement_error_controls_mas"][1])
        model = pd.read_csv(self.out/"geometry.csv")
        self.assertTrue((model.fixed_offset_error_2023_mas>165).all())

    def test_paired_scans(self):
        p = self.r["paired"]
        self.assertEqual((p["pairs"],p["transits"]),(511,59))
        self.assertLess(p["max_projection_change_mas"],.005)
        m = p["accelerated"]
        self.assertEqual(m["kept"],510)
        self.assertLess(abs(m["delta_parallax_mas"]),1.1*m["transit_errors"][4])
        np.testing.assert_allclose(m["acceleration_masyr2"],[.446,1.447],atol=.005)

    def test_circular_limit(self):
        # Independent brute-force scan of both signs of depth with the
        # radial velocity chosen to make position perpendicular to velocity.
        d = pd.read_csv(self.out/"geometry.csv")
        f = np.r_[-np.geomspace(.01,30,20000),np.geomspace(.01,30,20000)]
        for row in d.itertuples():
            q = row.outward_kms/row.projected_kms
            w = (q*q+np.sqrt(q**4+8*q*q))/2
            r = row.optimal_abs_depth_au/np.sqrt(w)
            speed2 = row.projected_kms**2 + (row.outward_kms/f)**2
            grid = r*np.hypot(1,f)*speed2/K**2
            self.assertAlmostEqual(grid.min(),row.min_circular_msun,places=5)
        for code in ["all_valid","status_zero"]:
            t = self.r["primary_rv"][code]
            self.assertLess(abs(t["slope"]),t["slope_se"])

    def test_neighborhood(self):
        f = self.r["field"]
        self.assertEqual(f["rows"],85)
        self.assertAlmostEqual(f["nearest_other_deg"],2.855,places=3)
        self.assertEqual(f["by_radius_deg"]["10"]["all_matches"],9)
        self.assertEqual(f["by_radius_deg"]["10"]["beyond_four"],5)

    def test_spectra_and_age(self):
        rp = self.r["rp"]
        self.assertEqual((rp["rows"],rp["complete"],rp["matched_angles"]),(72,69,65))
        for key in ["time","direction","total"]:
            self.assertGreater(rp[key]["correlation"],.997)
        self.assertEqual(self.r["classification"]["winners"],{"L2":22,"L1.5":2})
        np.testing.assert_allclose(self.r["masses_mjup"]["418"],[51.28,66.20],atol=.01)
        self.assertLess(self.r["masses_mjup"]["450"][1],68)
