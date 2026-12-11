"""Relative template scores. Adjacent wavelengths are correlated."""
import numpy as np
import pandas as pd

from .common import DATA


def scores(y, e, library, mask):
    # Profile out one multiplicative amplitude for every template at once.
    B = library[..., mask] / e[mask]
    b = y[mask] / e[mask]
    amplitude = np.sum(B*b, axis=-1) / np.sum(B*B, axis=-1)
    cost = np.sum((B*amplitude[..., None] - b)**2, axis=-1)
    return cost, amplitude


def subtype(types, cost):
    bins = np.floor(types).astype(int)
    minima = {k: cost[bins == k].min() for k in np.unique(bins)}
    i = min(minima, key=minima.get)
    if i-1 not in minima or i+1 not in minima:
        return float(i)
    l, m, r = (minima[j] for j in (i-1, i, i+1))
    return i + 0.5*(l-r)/(l-2*m+r) if l+r > 2*m else float(i)


def reddening(w):
    # Cardelli, Clayton & Mathis (1989), R_V = 3.1. Return A_lambda / A_V.
    x = 1000 / w
    y = x - 1.82
    a = np.polynomial.polynomial.polyval(
        y, [1, .17699, -.50447, -.02427, .72085, .01979, -.77530, .32999])
    b = np.polynomial.polynomial.polyval(
        y, [0, 1.41338, 2.28305, 1.07233, -5.38434, -.62251, 5.30260, -2.09002])
    return np.where(x >= 1.1, a + b/3.1, (.574-.527/3.1)*x**1.61)


def classify(sid, out, recalibrate=False):
    with np.load(DATA / "spectra.npz") as file:
        pack = dict(file)
    if recalibrate:
        from .calibration import calibrate
        fresh = calibrate(DATA)
        for key, arr in fresh.items():
            if key.endswith("_id"):
                np.testing.assert_array_equal(pack[key], arr)
            else:
                np.testing.assert_allclose(pack[key], arr, rtol=1e-7, atol=1e-30)
        pack = fresh
    if str(pack["target_id"].item()) != sid or int(sid) in pack["templates_id"]:
        raise ValueError("Invalid template or target identity")
    w, flux, err = pack["wave"], pack["target_flux"][0], pack["target_err"][0]
    library, errors = pack["templates_flux"], pack["templates_err"]
    refs = pd.read_csv(DATA / "types.csv").set_index("source_id").loc[pack["templates_id"]]
    sn = (w > 800) & (w < 950)
    refs["snr"] = np.nanmedian((library / errors)[:, sn], axis=1)
    use = refs.snr.to_numpy() >= 15
    lib, errors, refs = library[use], errors[use], refs.loc[use].copy()
    types = refs.subtype.to_numpy()
    m = (w >= 700) & (w <= 1000)
    cost, scale = scores(flux, err, lib, m)
    refs["score"] = cost
    best = np.argmin(cost)
    late_m = np.where(types < 10, cost, np.inf).argmin()
    fits = pd.DataFrame(dict(wavelength_nm=w, flux=flux, error=err,
        best=lib[best]*scale[best], best_M=lib[late_m]*scale[late_m], fitted=m))
    fits.to_csv(out / "spectrum.csv", index=False)
    # Hold out every comparison dwarf, fitting only the remaining spectra.
    estimates = []
    for i in range(len(refs)):
        others = np.arange(len(refs)) != i
        c, _ = scores(lib[i], errors[i], lib[others], m)
        estimates.append(subtype(types[others], c))
    refs["predicted_when_held_out"] = estimates
    diff = estimates - types
    near = (types >= 9) & (types <= 14)
    windows = []
    for lo, hi in [(700, 1000), (750, 1000), (700, 950), (780, 980), (660, 1020)]:
        for cut in (15, 30):
            keep = refs.snr.to_numpy() >= cut
            c, _ = scores(flux, err, lib[keep], (w >= lo) & (w <= hi))
            windows.append(dict(lo_nm=lo, hi_nm=hi, min_snr=cut, n=keep.sum(),
                                best=refs[keep].iloc[c.argmin()].optical,
                                subtype=subtype(types[keep], c)))
    pd.DataFrame(windows).to_csv(out / "windows.csv", index=False)
    # Two alternatives to a simple spectral match. Fit a linear additive
    # contaminant or allow each template an extinction from 0 to 8 mag.
    baseline = []
    for row in lib:
        B = np.column_stack([row[m]/np.median(row[m]), np.ones(m.sum()), (w[m]-850)/150])
        A = B/err[m, None]
        y = flux[m]/err[m]
        baseline.append(np.sum((A @ np.linalg.lstsq(A, y, rcond=None)[0] - y)**2))
    refs["baseline_score"] = baseline
    av = np.arange(0, 8.01, 0.05)
    attenuation = 10**(-0.4 * av[:, None] * reddening(w))
    grid = np.array([scores(flux, err, lib*f, m)[0] for f in attenuation])
    refs["reddened_score"] = grid.min(axis=0)
    refs["best_av"] = av[grid.argmin(axis=0)]
    refs.sort_values("score").to_csv(out / "templates.csv")
    return dict(n_templates=len(refs), best_name=refs.iloc[best]["name"],
                best_type=refs.iloc[best].optical, subtype=subtype(types, cost),
                best_score=cost[best], best_M_score=cost[late_m], samples=m.sum(),
                best_M_reddened=grid[:, types < 10].min(),
                additive_best=refs.iloc[np.argmin(baseline)].optical,
                n_near=near.sum(), rms_M9_L4=np.sqrt(np.mean(diff[near]**2)),
                rms_all=np.sqrt(np.mean(diff**2)), window_winners=sorted({v["best"] for v in windows}),
                window_type_range=[fn(v["subtype"] for v in windows) for fn in (min, max)])
