"""Near-simultaneous relative astrometry and tests of orbital geometry."""
import numpy as np
import pandas as pd
from astropy.table import Table
from scipy.integrate import solve_ivp
from scipy.stats import linregress

from .astrometry import observations, robust, solve
from .common import DATA, ROOT
from .dynamics import K


def paired_data(sid, file):
    d = observations(sid, file)
    t = Table.read(file, format="ascii.ecsv")
    # Match the same astrometric-field strip. Bright and faint stars
    # have different effective observing times due to detector gating.
    strips = {int(r["transit_id"]): np.flatnonzero(r["used_by_agis_al"]) for r in t}
    if not all(len(r["obs_time_tcb"]) == 10 for r in t):
        raise ValueError("Unexpected detector layout")
    index = np.concatenate([strips[int(i)] for i in d.transit.unique()])
    if len(index) != len(d):
        raise ValueError("Mismatch in accepted CCD rows")
    d["strip"] = index
    return d.sort_values("time").reset_index(drop=True)


def design(d):
    t, th, f = d[["time", "angle", "factor"]].to_numpy().T
    s, c = np.sin(th), np.cos(th)
    return np.column_stack([s,c,t*s,t*c,f,.5*t*t*s,.5*t*t*c])


def paired_scans(a, c, out):
    primary = paired_data(a.name, ROOT/"orbit/inputs/primary.ecsv")
    target = paired_data(c.name, DATA/"astrometry.ecsv")
    primary["row"] = np.arange(len(primary))
    match = pd.merge_asof(target, primary, on="time", by="strip", direction="nearest",
                          tolerance=4/31557600, suffixes=("_c", "_a")).dropna(subset=["row"])
    if match.row.duplicated().any():
        raise ValueError("Duplicate CCD association")
    left = target.loc[match.index]
    right = primary.loc[match.row.astype(int)]
    H = design(left)
    # Subtract the very small mismatch between the two scan projections.
    pa = robust(design(primary), primary.along.to_numpy(), primary.err.to_numpy())[0]
    correction = (H-design(right)) @ pa
    y = left.along.to_numpy()-right.along.to_numpy()-correction
    e = np.hypot(left.err.to_numpy(),right.err.to_numpy())
    dt = (left.time.to_numpy()-right.time.to_numpy())*31557600
    tid = left.transit.to_numpy()
    stats = dict(pairs=len(y), transits=len(np.unique(tid)),
                 max_dt_s=np.max(abs(dt)), max_projection_change_mas=np.max(abs(correction)))
    for name,n in [("linear",5), ("accelerated",7)]:
        X = H[:, :n]
        p, se, ok, sigma, jitter, _ = robust(X,y,e)
        idx = [np.flatnonzero(ok & (tid == v)) for v in np.unique(tid[ok])]
        rng = np.random.default_rng(90)
        trials = []
        for _ in range(1000):
            k = np.concatenate([idx[j] for j in rng.integers(len(idx),size=len(idx))])
            trials.append(solve(X[k],y[k],sigma[k])[0])
        stats[name] = dict(kept=ok.sum(), transits=len(idx), jitter_mas=jitter,
                           pm_masyr=p[2:4], delta_parallax_mas=p[4], acceleration_masyr2=p[5:],
                           formal_errors=se, transit_errors=np.std(trials,axis=0))
    pd.DataFrame(dict(transit_c=tid, transit_a=right.transit.to_numpy(), strip=left.strip.to_numpy(),
                      dt_s=dt, along_difference_mas=y, err_mas=e, used=ok,
                      residual_mas=y-X@p)).to_csv(out/"paired_scans.csv",index=False)
    return stats


def geometry(delta_mas, model, c):
    # Circular orbits require r dot v = 0. At q = (depth / projected
    # separation)^2 this fixes v_los^2 = v_out^2 / q. Minimize the total
    # mass required over q > 0, using the positive stationary root.
    r = (delta_mas-np.array(model["origin_mas"]))/c.parallax
    v = (np.array([c.pmra,c.pmdec])-model["pm_ab"])*4.74047/c.parallax
    a = v@v
    outward = r@v/np.linalg.norm(r)
    b = outward**2
    q = (b+np.sqrt(b*b+8*a*b))/(2*a)
    min_mass = np.linalg.norm(r)*(a+b/q)*np.sqrt(1+q)/K**2 if q else np.linalg.norm(r)*a/K**2
    return dict(outward_kms=outward, projected_kms=np.sqrt(a),
                outward_masyr=outward*c.parallax/4.74047,
                min_circular_msun=min_mass, optimal_abs_depth_au=np.sqrt(q)*np.linalg.norm(r))


def primary_rv(a, c, delta_mas, models, folder, out, uk):
    from orbit_check import START
    t = Table.read(folder/"EPOCH_PARAMETERS_RVS_SINGLE.ecsv", format="ascii.ecsv")
    if str(t.meta["source_id"]) != a.name:
        raise ValueError("Velocity measurements are not for A")
    t = t[t["rv_validity_flag"]]
    year = 2010+np.asarray(t["obs_time_rv"])/365.25
    rv = np.asarray(t["radial_velocity"], float)
    clean = np.asarray(t["outlier_status"]) == 0
    summary = dict(years=[year.min(),year.max()])
    for label, m in [("all_valid",np.ones(len(rv),bool)), ("status_zero",clean)]:
        line = linregress(year[m], rv[m])
        summary[label] = dict(n=m.sum(), median_kms=np.median(rv[m]), sd_kms=np.std(rv[m]),
                              slope=line.slope, slope_se=line.stderr)
    dates = uk.year.to_numpy()
    factors = uk[["parallax_factor_east","parallax_factor_north"]].to_numpy()
    reg = uk[["observed_east","observed_north"]].to_numpy()-uk[["frame_east","frame_north"]].to_numpy()
    raw = uk[["raw_east","raw_north"]].to_numpy()
    pred_c = uk[["observed_east","observed_north"]].to_numpy()-raw
    def shifts(x):
        return x[1:]-x[0]
    summary["ukirt_minus_c_motion_mas"] = shifts(reg)-shifts(pred_c)
    rows = []
    for name, model in models.items():
        state = np.asarray(model["state"])
        ma, mb = state[6:]
        gm = 4*np.pi**2*(ma+mb)*a.parallax**3

        def rhs(_, s):
            return np.r_[s[3:], -gm*s[:3]/np.linalg.norm(s[:3])**3]

        orbit = solve_ivp(rhs, (START,max(year.max(),dates.max())), state[:6], dense_output=True,
                          method="DOP853", rtol=1e-9, atol=1e-9)
        if not orbit.success:
            raise ValueError(orbit.message)
        reflex = -mb/(ma+mb)*orbit.sol(year)[5]*4.74047/a.parallax
        slope = linregress(year[clean],reflex[clean]).slope
        geom = geometry(delta_mas,model,c)
        # A feature fixed relative to A in sky coordinates follows A's
        # apparent displacement, including annual parallax and inner reflex.
        primary = ((dates[:,None]-2017.5)*model["pm_ab"] + factors*a.parallax
                   - mb/(ma+mb)*orbit.sol(dates)[:2].T)
        drift = shifts(reg)-shifts(primary)
        rows.append(dict(model=name, **geom,
                         fixed_offset_error_2019_mas=np.linalg.norm(drift[0]),
                         fixed_offset_error_2023_mas=np.linalg.norm(drift[1]),
                         drift_east_mas=drift[1,0],drift_north_mas=drift[1,1],
                         abs_rv_slope_kmsyr=abs(slope),
                         median_abs_reflex_kms=np.median(abs(reflex[clean]))))
    df = pd.DataFrame(rows)
    df.to_csv(out/"geometry.csv",index=False)
    return summary
