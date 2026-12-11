"""Weighted five-parameter fit in the tangent plane at epoch J2017.5."""
import numpy as np
import pandas as pd
from astropy.table import Table
from scipy.optimize import brentq

from .common import DATA

YEAR_NS = 365.25 * 86400 * 1e9


def observations(sid, path=DATA / "astrometry.ecsv"):
    t = Table.read(path, format="ascii.ecsv")
    if str(t.meta["source_id"]) != sid:
        raise ValueError("Epoch astrometry does not belong to search result")
    rows = []
    for tr in t:
        for i, y in enumerate(tr["centroid_pos_al"]):
            if not tr["used_by_agis_al"][i]:
                continue
            time = (float(tr["obs_time_tcb"][i]) + float(tr["obs_time_bary_corr"])) / YEAR_NS
            rows.append((tr["transit_id"], time - 7.5, np.deg2rad(tr["scan_pos_angle"][i]),
                         tr["parallax_factor_al"], y, tr["centroid_pos_error_al"][i]))
    frame = pd.DataFrame(rows, columns=["transit", "time", "angle", "factor", "along", "err"])
    frame = frame.astype({c: float for c in frame if c != "transit"}).dropna()
    return frame[frame.err > 0].reset_index(drop=True)


def solve(A, y, err):
    # Whiten the rows, then solve via SVD, without inverting the normal matrix.
    X = A / err[:, None]
    u, s, vt = np.linalg.svd(X, full_matrices=False)
    if s.min() < s.max() * 1e-12:
        raise ValueError("Singular scan geometry")
    inv = vt.T / s
    p = inv @ (u.T @ (y / err))
    chi2 = np.sum(((y - A @ p) / err)**2)
    return p, np.linalg.norm(inv, axis=1), chi2


def robust(A, y, err):
    keep = np.ones(len(y), bool)
    for _ in range(12):
        def excess(j):
            return (solve(A[keep], y[keep], np.hypot(err[keep], j))[2]
                    - (keep.sum() - A.shape[1]))
        jitter = brentq(excess, 0, 50) if excess(0) > 0 else 0.
        sigma = np.hypot(err, jitter)
        p, se, chi2 = solve(A[keep], y[keep], sigma[keep])
        mask = np.abs(y - A @ p) < 4 * sigma
        if np.array_equal(keep, mask):
            return p, se, mask, sigma, jitter, chi2
        keep = mask
    raise ValueError("Clipping did not converge")


def fit(obj, out):
    d = observations(obj.name)
    t, th, f, y, e = d[["time", "angle", "factor", "along", "err"]].to_numpy().T
    s, c = np.sin(th), np.cos(th)
    A = np.stack([s, c, t*s, t*c, f], axis=1)
    p, se, keep, sigma, jitter, chi2 = robust(A, y, e)
    no_plx = solve(A[keep, :4], y[keep], sigma[keep])[2]
    sections = {}
    for name, mask in [("early", t < np.median(t)), ("late", t >= np.median(t)),
                       ("sin_positive", s >= 0), ("sin_negative", s < 0)]:
        v, err, ok, *_ = robust(A[mask], y[mask], e[mask])
        sections[name] = dict(parallax_mas=v[4], formal_error=err[4], n=ok.sum())
    tids = d.transit.to_numpy()
    groups = np.unique(tids)
    indices = [np.flatnonzero(tids == tid) for tid in groups]
    rng = np.random.default_rng(1)
    boot = []
    # Match Wonder's resampling convention, including the one clipped CCD.
    for _ in range(400):
        chosen = rng.choice(len(groups), len(groups))
        k = np.concatenate([indices[j] for j in chosen])
        boot.append(solve(A[k], y[k], sigma[k])[0])
    d["used"] = keep
    d["sigma_mas"] = sigma
    d["residual_mas"] = y - A @ p
    d["parallax_signal_mas"] = y - A[:, :4] @ p[:4]
    d.to_csv(out / "scans.csv", index=False)
    phot = Table.read(DATA / "photometry.ecsv", format="ascii.ecsv")
    if str(phot.meta["source_id"]) != obj.name:
        raise ValueError("Photometry source does not match")
    mag = np.asarray(phot["g_mag"], dtype=float)
    return dict(input_ccds=len(d), used_ccds=keep.sum(), transits=len(groups),
                jitter_mas=jitter, position_offsets_mas=p[:2],
                pm_mas_yr=p[2:4], pm_formal_error=se[2:4], parallax_mas=p[4],
                formal_error_mas=se[4], transit_bootstrap_mas=np.std(boot, axis=0)[4],
                delta_chi2_without_parallax=no_plx - chi2, split_fits=sections,
                photometry=dict(n=len(mag), median_G=np.nanmedian(mag),
                    robust_scatter_mag=1.4826*np.nanmedian(abs(mag-np.nanmedian(mag))),
                    std_mag=np.nanstd(mag)))
