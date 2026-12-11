"""Forward model of possible bound orbits, conditional on projected separation."""
import numpy as np

K = 29.7847  # circular velocity in km/s at 1 au for one solar mass


def kepler(mean, e):
    # Starting at pi avoids divergent steps at high eccentricity.
    E = np.full_like(mean, np.pi)
    for _ in range(30):
        step = (E - e*np.sin(E) - mean) / (1 - e*np.cos(E))
        E -= step
        if np.max(np.abs(step)) < 1e-11:
            return E
    raise ArithmeticError("Kepler iteration failed")


def simulate(rng, prior, mass, projected, speeds):
    sample = []
    for _ in range(40):
        n = 100000
        a = 10**rng.uniform(2, 5, n)
        e = np.sqrt(rng.random(n)) if prior == "thermal" else rng.uniform(0, .95, n)
        E = kepler(rng.uniform(0, 2*np.pi, n), e)
        sin, cos, b = np.sin(E), np.cos(E), np.sqrt(1-e**2)
        x, y = a*(cos-e), a*b*sin
        i = np.sqrt(1-rng.uniform(-1, 1, n)**2)
        phi = rng.uniform(0, 2*np.pi, n)
        nx, ny = i*np.cos(phi), i*np.sin(phi)
        sep2 = x*x + y*y - (x*nx+y*ny)**2
        ok = np.abs(np.sqrt(np.maximum(sep2, 0))/projected - 1) < .03
        v = K*np.sqrt(mass/a) / (1-e*cos)
        vx, vy = -v*sin, v*b*cos
        vr = vx*nx + vy*ny
        vt = np.sqrt(np.maximum(vx**2 + vy**2 - vr**2, 0))
        sample.append(np.column_stack([a[ok], vt[ok], abs(vr[ok])]))
    a, vt, vr = np.concatenate(sample).T
    return dict(draws=4_000_000, retained=len(a),
                vt_kms_p16_p50_p84=np.percentile(vt, [16, 50, 84]),
                abs_rv_kms_p84=np.percentile(vr, 84),
                long_baseline_percentiles=[100*np.mean(vt < s) for s in speeds],
                median_period_yr=np.median(np.sqrt(a**3/mass)))


def dynamics(obj, host, pair, meta):
    mass = meta["system_mass_msun"]
    sep = pair["projected_au"]
    velocity = lambda pm: 4.74047*np.hypot(obj.pmra-pm[0], obj.pmdec-pm[1])/obj.parallax
    speeds = {name: velocity(pm) for name, pm in meta["host_pm"].items()}
    bounds = [min(speeds.values()), max(speeds.values())]
    esc = K*np.sqrt(2*mass/sep)
    rng = np.random.default_rng(11)
    count = meta["wonder_field_count_10deg"]
    return dict(system_mass_msun=mass, escape_ceiling_kms=esc,
                long_baseline_speeds_kms=speeds, gaia_only_kms=velocity((host.pmra, host.pmdec)),
                radial_ceilings_kms=[np.sqrt(max(0, esc**2-s**2)) for s in bounds],
                field_count_from_wonder=count,
                expected_neighbors=(count-1)*(obj.sep_arcsec/36000)**2,
                simulations={prior: simulate(rng, prior, mass, sep, bounds)
                             for prior in ["thermal", "uniform"]})
