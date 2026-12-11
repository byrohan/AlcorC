"""Test whether Alcor C could be bound, without assuming that it is."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from astropy import units as u
from astropy.coordinates import SkyCoord
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares

from alcor.astrometry import observations, robust, solve
from alcor.common import DATA, ROOT, digest, verify, write_json
from alcor.dynamics import K
from alcor.infrared import measure
from alcor.search import read

BASE = ROOT / "orbit"
INPUT = BASE / "inputs"
EPOCH = 2017.5
START = 2009.2047
HIP = 1991.25
YEAR_GAP = EPOCH - HIP


def curvature(sid, path, seed):
    """Return the measured acceleration and the projection for fitting models."""
    d = observations(sid, path)
    t, th, f, y, e = d[["time", "angle", "factor", "along", "err"]].to_numpy().T
    s, c = np.sin(th), np.cos(th)
    A = np.column_stack([s, c, t*s, t*c, f, .5*t*t*s, .5*t*t*c])
    p, se, keep, sigma, jitter, _ = robust(A, y, e)
    # Use the identical scan dates, mask, directions and weights for each orbit.
    W = np.zeros((7, len(t)))
    W[:, keep] = np.linalg.pinv(A[keep]/sigma[keep, None])/sigma[keep]
    np.testing.assert_allclose(W @ y, p, atol=1e-9)
    tids = d.transit.to_numpy()
    groups = [np.flatnonzero(keep & (tids == k)) for k in np.unique(tids[keep])]
    rng = np.random.default_rng(seed)
    draws = []
    for _ in range(1000):
        idx = np.concatenate([groups[j] for j in rng.choice(len(groups), len(groups))])
        draws.append(solve(A[idx], y[idx], sigma[idx])[0])
    boot = np.std(draws, axis=0)
    splits = [robust(A[m], y[m], e[m])[0][5:] for m in (s > 0, s <= 0)]
    cubic = robust(np.column_stack([A, t**3*s/6, t**3*c/6]), y, e)[0]
    # Honest out-of-sample check with entire transits held back, no CCD mixing.
    folds = np.array_split(rng.permutation(np.unique(tids)), 5)
    errors = {}
    for n in [5, 7]:
        residual = []
        for fold in folds:
            test = np.isin(tids, fold)
            estimate = robust(A[~test, :n], y[~test], e[~test])[0]
            residual.extend(y[test] - A[test, :n] @ estimate)
        errors[str(n)] = np.median(np.abs(residual))
    stats = dict(source_id=sid, n=len(d), n_kept=int(keep.sum()), transits=len(groups),
                 pm_masyr=p[2:4], plx_mas=p[4], plx_bootstrap_mas=boot[4],
                 acceleration_masyr2=p[5:], nominal_errors=se[5:], transit_errors=boot[5:],
                 opposite_scan_fits=splits, cubic_acceleration=cubic[5:7],
                 jitter_mas=jitter, held_out_median_abs_error_mas=errors)
    return stats, (t, A[:, :2], W, p)


def offsets(start, end):
    x, y = SkyCoord(*start, unit="deg").spherical_offsets_to(SkyCoord(*end, unit="deg"))
    return np.array([x.to_value(u.mas), y.to_value(u.mas)])


class InnerPair:
    """Fit A and B alone. All vectors use mas and Julian years."""

    def __init__(self, primary, hip, hgca, scans):
        self.plx = primary.parallax
        self.hip_offset = offsets([primary.ra, primary.dec], [hip.ra, hip.dec])
        self.hip_pm = np.array([hgca.pmRAhip, hgca.pmDEhip])
        self.hip_error = np.array([hgca.e_pmRAhip, hgca.e_pmDEhip])
        self.images = pd.read_csv(INPUT / "imaging.csv")
        self.measured = self.images[["first","second"]].to_numpy(copy=True)
        self.errors = self.images[["sigma_first","sigma_second"]].to_numpy()
        rho, pa = self.measured[0]
        dr, dpa = self.errors[0]
        sn, cs = np.sin(np.deg2rad(pa)), np.cos(np.deg2rad(pa))
        self.measured[0] = rho*np.array([sn, cs])
        jac = np.array([[sn, rho*cs], [cs, -rho*sn]])
        self.cov = jac @ np.diag([dr**2, np.deg2rad(dpa)**2]) @ jac.T
        t, self.directions, self.W, self.p = scans
        self.times = np.r_[self.images.epoch.to_numpy(), HIP,
                           hgca.EpochRAhip, hgca.EpochDEhip,
                           hgca.EpochRAgaia, hgca.EpochDEgaia, EPOCH, EPOCH+t]

    def forecast(self, state):
        """Integrate B relative to A, then project A's reflex onto Gaia's scans."""
        ma, mb = state[6:]
        gm = 4*np.pi**2*(ma+mb)*self.plx**3

        def rhs(_, q):
            f = -gm/(q[0]**2 + q[1]**2 + q[2]**2)**1.5
            return [q[3], q[4], q[5], f*q[0], f*q[1], f*q[2]]

        yy = np.empty((len(self.times), 6))
        for stop, use in [(self.times.min(), self.times < START),
                          (self.times.max(), self.times >= START)]:
            orbit = solve_ivp(rhs, (START, stop), state[:6], method="DOP853",
                              dense_output=True, rtol=1e-9, atol=1e-9)
            if not orbit.success:
                raise ArithmeticError(orbit.message)
            yy[use] = orbit.sol(self.times[use]).T
        primary = -mb/(ma+mb) * yy
        reflex = self.W @ np.sum(self.directions*primary[9:, :2], axis=1)
        com = self.p[2:4] - reflex[2:4]
        origin = self.p[:2] - reflex[:2]
        hip_xy = origin - com*YEAR_GAP + primary[3, :2]
        hip_pm = com + primary[[4, 5], [3, 4]]
        edr3_pm = com + primary[[6, 7], [3, 4]]
        return dict(image_residuals_mas=yy[:3,:2]-self.measured, pm_ab=com,
                    hip_pm=hip_pm, hip_offset_error_mas=hip_xy-self.hip_offset,
                    gaia_acceleration=reflex[5:7], edr3_check_pm=edr3_pm,
                    a_reflex_pm=reflex[2:4], origin_mas=origin,
                    inner_specific_energy=(.5*np.sum(state[3:6]**2)-gm/np.linalg.norm(state[:3]))
                    / self.plx**2)

    def fit(self, floor, subset="both", loose=False):
        whitening = np.linalg.inv(np.linalg.cholesky(self.cov + np.eye(2)*floor**2))
        chord_err, accel_err, mass_err = (.2, .1, [.15, .10]) if loose else (.06, .05, [.08, .05])

        def objective(state):
            m = self.forecast(state)
            delta = m["image_residuals_mas"]
            mmt = whitening @ delta[0] if subset != "P1640" else []
            p1640 = (delta[1:]/np.hypot(self.errors[1:], floor)).ravel() if subset != "MMT" else []
            return np.r_[mmt, p1640, (m["hip_pm"]-self.hip_pm)/(.6 if loose else self.hip_error),
                         m["hip_offset_error_mas"]/(chord_err*YEAR_GAP),
                         (m["gaia_acceleration"]-self.p[5:7])/accel_err,
                         (state[6:]-[1.82,.30])/mass_err]

        fits = []
        for z, vz in [(120, 45), (500, 0), (-300, 45), (500, 50)]:
            x0 = [-472, -935, z, 20, 25, vz, 1.82, .30]
            trial = least_squares(objective, x0, x_scale="jac", max_nfev=140,
                                  bounds=([-900,-1300,-2200,-100,-100,-100,1.3,.09],
                                          [-50,-500,2200,100,100,100,2.3,.65]))
            if trial.success and self.forecast(trial.x)["inner_specific_energy"] < 0:
                fits.append(trial)
        if not fits:
            raise ArithmeticError("No converged bound inner-pair solution")
        answer = min(fits, key=lambda a: a.cost)
        return dict(self.forecast(answer.x), state=answer.x, score=2*answer.cost,
                    n_residuals=len(answer.fun), n_parameters=len(answer.x),
                    image_floor_mas=floor, imaging=subset, loose=loose)


def limits(pm_c, pm_ab, parallax, separation_au, mass):
    """Necessary bounds on the unobserved velocity and depth, not a probability."""
    vt = 4.74047*np.linalg.norm(pm_c-pm_ab)/parallax
    esc = K*np.sqrt(2*mass/separation_au)
    rmax = 2*K**2*mass/vt**2
    return dict(transverse_kms=vt, projected_au=separation_au, escape_ceiling_kms=esc,
                possible_at_zero_depth=bool(esc > vt),
                rv_ceiling_kms=np.sqrt(max(esc**2-vt**2, 0)),
                depth_ceiling_au=np.sqrt(max(0, rmax**2-separation_au**2)))


def run(out):
    verify()
    for name, checksum in json.loads((BASE / "inputs.json").read_text()).items():
        if digest(INPUT/name) != checksum:
            raise ValueError(f"Failed checksum for {name}")
    out.mkdir(parents=True, exist_ok=True)
    meta = json.loads((DATA/"ancillary.json").read_text())
    a_id, c_id = meta["host_id"], meta["ap_xp"]["source_id"]
    stars = read("dr4").set_index("source_id")
    a, c = stars.loc[a_id], stars.loc[c_id]
    hip = pd.read_csv(INPUT/"hip.txt").iloc[0]
    hgca = pd.read_csv(INPUT/"hgca.txt", sep="\t", comment="#",
                       dtype=str).iloc[-1]
    if hgca.Gaia.strip() != a_id or int(hgca.HIP) != int(hip.hip):
        raise ValueError("HGCA ID mismatch")
    hgca = pd.to_numeric(hgca, errors="coerce")
    rv = pd.read_csv(INPUT/"rv.txt", dtype={"source_id":str}).set_index("source_id")
    if not pd.isna(rv.loc[c_id, "radial_velocity"]):
        raise ValueError("RV available for C. Revisit the bounds.")
    a_fit, scans = curvature(a_id, INPUT/"primary.ecsv", seed=9)
    c_fit, _ = curvature(c_id, DATA/"astrometry.ecsv", seed=10)
    inner = InnerPair(a, hip, hgca, scans)
    models = {}
    # The candidate does not enter any of the inner orbit fits.
    for name, floor, which in [("published",0,"both"), ("MMT_only",0,"MMT"),
                               ("P1640_only",0,"P1640"), ("floor_5",5,"both"),
                               ("floor_10",10,"both"), ("floor_20",20,"both"),
                               ("loose",20,"both")]:
        models[name] = inner.fit(floor, which, loose=name=="loose")
    pm_c = np.array([c.pmra, c.pmdec])
    delta = offsets([a.ra, a.dec], [c.ra, c.dec])
    raw = limits(pm_c, [a.pmra, a.pmdec], c.parallax, np.linalg.norm(delta)/c.parallax,
                 meta["system_mass_msun"])
    for m in models.values():
        sep = np.linalg.norm(delta-m["origin_mas"])/c.parallax
        m["outer"] = limits(pm_c, m["pm_ab"], c.parallax, sep, meta["system_mass_msun"])
        # Check how replacing the shared reference mass changes the limit.
        m["outer_with_fitted_mass"] = limits(pm_c, m["pm_ab"], c.parallax, sep,
                                              m["state"][6:].sum()+.057)
    corrected = measure(c, dict(meta, wonder_mirror_seed_deg=[hip.ra, hip.dec]))
    plx_sigma = np.hypot(a.parallax_error, c.parallax_error)
    result = dict(primary=a_fit, candidate=c_fit, primary_rv_kms=rv.loc[a_id, "radial_velocity"],
                  candidate_rv_kms=None, uncorrected=raw, models=models,
                  hip_to_dr4_chord=-inner.hip_offset/YEAR_GAP,
                  rechecked_Ks=corrected["magnitudes"]["k"],
                  hgca_constant_motion_chi2=hgca.chi2,
                  hgca_gaia_pm=[hgca.pmRA, hgca.pmDE],
                  catalog_depth_error_au=206265*1000*plx_sigma/c.parallax**2,
                  relative_outer_accel_cap_masyr2=4*np.pi**2*meta["system_mass_msun"]
                  * c.parallax / raw["projected_au"]**2)
    write_json(out/"binding.json", result)
    table = pd.DataFrame([dict(case=k, score=v["score"], pm_east=v["pm_ab"][0],
                               pm_north=v["pm_ab"][1], **v["outer"]) for k,v in models.items()])
    table.to_csv(out/"sensitivity.csv", index=False)
    from alcor.binding_plot import binding_plot
    binding_plot(out, result)
    print(table.round(3).to_string(index=False))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=BASE/"results")
    run(parser.parse_args().out)
