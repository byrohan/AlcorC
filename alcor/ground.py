"""Ground-based slopes and a test of the Gaia epoch fit at three UKIRT dates."""
import numpy as np
import pandas as pd
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
from astropy.utils import iers

from .common import DATA

iers.conf.auto_download = False


def year(mjd):
    return 2000 + (mjd - 51544.5) / 365.25


def annual(obj, mjd, plx):
    pos = get_body_barycentric("earth", Time(mjd, format="mjd"))
    x, y, z = pos.xyz.to_value("au")
    a, d = np.deg2rad([obj.ra, obj.dec])
    return plx * np.column_stack([x*np.sin(a) - y*np.cos(a),
        (x*np.cos(a) + y*np.sin(a))*np.sin(d) - z*np.cos(d)])


def line(t, xy, err):
    slopes, errors, residuals = [], [], []
    A = np.column_stack([np.ones(len(t)), t - 2012])
    for y, e in zip(xy.T, err.T):
        B = A / e[:, None]
        v = np.linalg.lstsq(B, y / e, rcond=None)[0]
        slopes.append(v[1])
        errors.append(np.linalg.norm(np.linalg.pinv(B)[1]))
        residuals.append(y - A @ v)
    return dict(pm_mas_yr=slopes, errors=errors, n=len(t),
                span_yr=np.ptp(t)), np.array(residuals).T


def ground(obj, astrometry, meta, out):
    ps = pd.read_csv(DATA / "ps1_detections.csv")
    u = pd.read_csv(DATA / "uhs_detections.csv").sort_values("mjdObs")
    k = pd.read_csv(DATA / "2mass_reject_table.csv").query("rd_flg == 2 and k_snr > 50")
    points = []
    for b in "jh":
        r = meta["2mass"][b]
        points.append(("2MASS", b.upper(), meta["2mass_epoch"], r["ra"], r["dec"], 350))
    for r in k.itertuples():
        points.append(("2MASS reject", "Ks", year(r.jdate - 2400000.5), r.ra, r.dec, 300))
    sd = meta["sdss"]
    points.append(("SDSS", "", year(sd["mjd"]), sd["ra"], sd["dec"], 150))
    for r in ps.itertuples():
        points.append(("PS1", r.band, year(r.obsTime), r.ra, r.dec, 100))
    for r in u.itertuples():
        band = {3: "J", 4: "H", 5: "K"}[r.filterID]
        points.append(("UKIRT", band, year(r.mjdObs), r.ra, r.dec, 100))
    d = pd.DataFrame(points, columns=["survey", "band", "year", "ra", "dec", "err"])
    t = d.year.to_numpy()
    xy = (d[["ra", "dec"]].to_numpy() - [obj.ra, obj.dec]) * [np.cos(np.deg2rad(obj.dec)), 1] * 3.6e6
    err = np.repeat(d.err.to_numpy(dtype=float)[:, None], 2, axis=1)
    ps1 = (d.survey == "PS1").to_numpy()
    _, resid = line(t[ps1], xy[ps1], err[ps1])
    err[ps1] = np.maximum(20, 1.4826*np.median(abs(resid), axis=0))
    ok = np.ones(len(t), bool)
    ok[ps1] = (abs(resid) < 3*err[ps1]).all(axis=1)
    original = ok & d.survey.isin(["2MASS", "PS1", "SDSS"]).to_numpy()
    ukirt = (d.survey == "UKIRT").to_numpy()
    reject = (d.survey == "2MASS reject").to_numpy()
    results = {}
    for name, m in [("ps1", ok & ps1), ("early", original),
                    ("with_reject_table", original | reject), ("with_ukirt", original | ukirt)]:
        results[name] = line(t[m], xy[m], err[m])[0]
    # UKIRT slope uses only the three UKIRT positions, conditional on parallax.
    par = annual(obj, u.mjdObs.to_numpy(), obj.parallax)
    results["ukirt"] = line(t[ukirt], xy[ukirt]-par, np.full_like(par, 60.))[0]
    results["ukirt_no_parallax_correction"] = line(t[ukirt], xy[ukirt], np.full_like(par, 60.))[0]
    results["mko"] = dict(zip(d.loc[ukirt, "band"], u.aperMag3))
    # All positions are compared to the epoch fit, including after Gaia's time span.
    model = (annual(obj, 51544.5 + (t-2000)*365.25, astrometry["parallax_mas"])
             + astrometry["position_offsets_mas"]
             + (t[:, None] - 2017.5) * astrometry["pm_mas_yr"])
    residual = xy - model
    results["ukirt_offsets_mas"] = residual[ukirt]
    results["ukirt_2023_radial_offset_mas"] = np.linalg.norm(residual[ukirt][-1])
    d["in_early_fit"] = original
    for label, data in [("observed", xy), ("predicted", model), ("residual", residual), ("sigma", err)]:
        d[[label+"_east_mas", label+"_north_mas"]] = data
    d.drop(columns="err").sort_values("year").to_csv(out / "positions.csv", index=False)
    return results
