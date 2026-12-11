"""Measure the local coordinate frame using stars other than Alcor A and C."""
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord

from .common import DATA
from .ground import annual, year


def controls(ref, field, t, center):
    # Gaia catalog coordinates are barycentric. Predict each reference's
    # apparent place on the exposure, including its own annual parallax.
    delta = ((year(t)-2017.5)*ref[["pmra", "pmdec"]].to_numpy()
             + annual(ref, t, ref.parallax.to_numpy()[:, None]))
    pred = SkyCoord(ref.ra + delta[:, 0]/3.6e6/np.cos(np.deg2rad(ref.dec)),
                    ref.dec + delta[:, 1]/3.6e6, unit="deg")
    obs = SkyCoord(field.ra, field.dec, unit="deg")
    ix, sep, _ = pred.match_to_catalog_sky(obs)
    rev = obs.match_to_catalog_sky(pred)[0]
    east, north = pred.spherical_offsets_to(obs[ix])
    x, y = center.spherical_offsets_to(pred)
    match = pd.DataFrame(dict(source_id=ref.source_id.to_numpy(), objID=field.objID.to_numpy()[ix],
                              x=x.arcsec, y=y.arcsec, east=east.mas, north=north.mas))
    return match[(sep.mas < 400) & (rev[ix] == np.arange(len(ix)))].copy()


def affine(match):
    # The origin is fixed at C. Its correction is the intercept, estimated
    # entirely from the other stars. A separate plane for each coordinate.
    X = np.column_stack([np.ones(len(match)), match.x, match.y])
    y = match[["east", "north"]].to_numpy()
    if len(match) < 6 or np.linalg.matrix_rank(X) != 3:
        raise ValueError("Insufficient field coverage")
    inv = np.linalg.pinv(X)
    coef = inv @ y
    leverage = np.sum(X*inv.T, axis=1)
    loo = (y-X@coef)/(1-leverage[:, None])
    return coef[0], np.linalg.norm(loo, axis=1), np.linalg.norm(inv[0])


def frames(c, a, ast, folder, out):
    ref = pd.read_csv(folder/"gaia_field.csv", dtype={"source_id": str})
    ref = ref[~ref.source_id.isin([c.name, a.name]) & ref.ruwe.lt(1.4)
              & ref.phot_g_mean_mag.gt(10) & ref.unreliable_astrometry.eq(False)]
    ref = ref.dropna(subset=["pmra", "pmdec", "parallax"]).reset_index(drop=True)
    uk = pd.read_csv(folder/"ukirt_field.csv")
    ps = pd.read_csv(folder/"ps1_field.csv")
    u = pd.read_csv(DATA/"uhs_detections.csv").sort_values("mjdObs")
    p = pd.read_csv(DATA/"ps1_detections.csv")
    # Recover each image ID by exact coordinate and object match.
    p = p.merge(ps[["objID","ra","dec","imageID"]], on=["objID","ra","dec"],
                how="left", validate="one_to_one")
    if p.imageID.isna().any():
        raise ValueError("Missing PS1 image")
    center = SkyCoord(c.ra, c.dec, unit="deg")
    rows, stars = [], []
    for name, sample in [("UKIRT", u), ("PS1", p)]:
        for v in sample.itertuples():
            if name == "UKIRT":
                t, image = v.mjdObs, v.multiframeID
                band = {3:"J", 4:"H", 5:"K"}[v.filterID]
                f = uk[uk.multiframeID == image]
                target = f[f.objID == v.objID].iloc[0]
                np.testing.assert_allclose([target.ra,target.dec], [v.ra,v.dec], rtol=0, atol=1e-8)
                candidates = f[f.extNum == target.extNum]
                f = f[(f.extNum == target.extNum) & (f["class"] == -1) &
                      (f.aperMag3 > 11.5) & (f.ppErrBits == 0)]
            else:
                t, image, band = v.obsTime, v.imageID, v.band
                f = ps[ps.imageID == image]
            m = controls(ref, f[f.objID != v.objID], t, center)
            corr, loo, leverage = affine(m)
            stars.append(m.assign(survey=name, image=image, loo_mas=loo))
            obs = np.array([s.mas for s in center.spherical_offsets_to(SkyCoord(v.ra,v.dec,unit="deg"))])
            par = annual(c, t, 1.)[0]
            pred = (ast["position_offsets_mas"] + (year(t)-2017.5)*ast["pm_mas_yr"]
                    + par*ast["parallax_mas"])
            raw = obs-pred
            resid = raw-corr
            row = dict(survey=name, image=image, band=band, mjd=t, year=year(t),
                       n=len(m), loo_median_mas=np.median(loo), intercept_noise_factor=leverage,
                       raw_mas=np.linalg.norm(raw), corrected_mas=np.linalg.norm(resid),
                       fraction_controls_closer=np.mean(loo < np.linalg.norm(resid)))
            for key, xy in [("frame",corr), ("raw",raw), ("residual",resid),
                            ("observed",obs), ("parallax_factor",par)]:
                row[key+"_east"], row[key+"_north"] = xy
            if name == "UKIRT":
                # Re-identify the target among all returned detections,
                # irrespective of archive quality flags or morphology.
                xy = center.spherical_offsets_to(SkyCoord(candidates.ra,candidates.dec,unit="deg"))
                distances = np.linalg.norm(np.column_stack([s.mas for s in xy])-pred-corr,axis=1)
                order = np.argsort(distances)
                row["nearest_is_target"] = candidates.objID.iloc[order[0]] == v.objID
                row["next_arcsec"] = distances[order[1]]/1000
                row["catalog_rows"] = len(candidates)
                for radius in [200,300]:
                    sub = m[np.hypot(m.x,m.y) < radius]
                    row[f"n_{radius}"] = len(sub)
                    row[f"corrected_{radius}_mas"] = np.linalg.norm(raw-affine(sub)[0])
            rows.append(row)
    d = pd.DataFrame(rows).sort_values("year")
    d.to_csv(out/"registration.csv", index=False)
    pd.concat(stars).to_csv(out/"controls.csv", index=False)
    return d


def ground_solution(d, out):
    """Fit C from UKIRT alone, using no Gaia measurement of its motion or distance."""
    g = d[d.survey == "UKIRT"]
    times = g.year.to_numpy()-2017.5
    H = np.kron(np.column_stack([np.ones(len(times)), times]), np.eye(2))
    factors = g[["parallax_factor_east","parallax_factor_north"]].to_numpy()
    H5 = np.column_stack([H, factors.ravel()])
    obs = g[["observed_east","observed_north"]].to_numpy()
    y = obs-g[["frame_east","frame_north"]].to_numpy()
    fit = np.linalg.pinv(H5)
    p = fit @ y.ravel()
    # At each field star, remove that star from all three affine fits.
    # Project the remaining astrometric errors onto the same time sampling.
    # This measures repeatability, including correlations across exposures.
    table = pd.read_csv(out/"controls.csv", dtype={"source_id":str})
    groups = [table[table.image == key].set_index("source_id") for key in g.image]
    common = sorted(set.intersection(*(set(k.index) for k in groups)))
    trials, shifts = [], []
    for sid in common:
        errors = []
        for sub in groups:
            X = np.column_stack([np.ones(len(sub)), sub.x, sub.y])
            use = sub.index != sid
            xy = sub[["east","north"]].to_numpy()
            coef = np.linalg.lstsq(X[use], xy[use], rcond=None)[0]
            errors.extend((xy[~use] - X[~use] @ coef)[0])
        shifts.append(np.subtract(errors[-2:],errors[:2]))
        trial = fit @ errors
        trials.append(dict(source_id=sid, pm_east=trial[2], pm_north=trial[3], parallax=trial[4]))
    err = pd.DataFrame(trials)
    err["shift_error_mas"] = np.linalg.norm(shifts,axis=1)
    err.to_csv(out/"ukirt_repeatability.csv", index=False)
    ps = d[d.survey == "PS1"]
    return dict(epochs=len(g), span_years=np.ptp(times), displacement_mas=y[-1]-y[0],
                displacement_error_controls_mas=np.percentile(np.linalg.norm(shifts,axis=1),[50,90,100]),
                pm_free_masyr=p[2:4], parallax_free_mas=p[4],
                pm_no_parallax_masyr=(np.linalg.pinv(H) @ y.ravel())[2:],
                residual_dof=len(H5)-H5.shape[1], repeat_stars=len(err),
                control_percentiles_16_50_84=err.iloc[:,1:4].quantile([.16,.5,.84]).to_dict("list"),
                ps1_median_mas=ps.corrected_mas.median(),
                ps1_by_filter=ps.groupby("band")[["residual_north","corrected_mas"]].median().to_dict("index"))
