"""Interpolate three model grids, keeping age, instrument and band separate."""
import re

import numpy as np
import pandas as pd

from .common import DATA

GRIDS = {"BHAC15": "BHAC15_iso.2mass.txt", "DUSTY00": "DUSTY00_models.txt",
         "COND03": "COND03_models.txt"}


def parse(path):
    tables = {}
    age = None
    for line in path.read_text(errors="replace").splitlines():
        line = line.lstrip("! ")
        match = re.match(r"t \(Gyr\)\s*=\s*([\d.]+)", line)
        if match:
            age = round(1000*float(match[1]), 6)
            tables[age] = []
        elif line.startswith("M/Ms"):
            cols = line.split()
            idx = [cols.index(x) for x in ["M/Ms", "Teff", "Mj", "Mh", "Mk"]]
        elif age is not None and re.match(r"\d+\.\d+", line):
            row = line.split()
            tables[age].append([float(row[i]) for i in idx])
    return {t: np.array(v) for t, v in tables.items() if v}


def relation(tables, age):
    lo = max(t for t in tables if t <= age)
    hi = min(t for t in tables if t >= age)
    a, b = tables[lo], tables[hi]
    weight = np.log(age/lo)/np.log(hi/lo) if hi > lo else 0.
    lower = max(.02, a[0, 0], b[0, 0])
    upper = min(.10, a[-1, 0], b[-1, 0])
    grid = np.union1d(a[:, 0], b[:, 0])
    grid = grid[(grid >= lower) & (grid <= upper)]
    values = {}
    for j, key in enumerate(["Teff", "j", "h", "k"], 1):
        left = np.interp(grid, a[:, 0], a[:, j])
        right = np.interp(grid, b[:, 0], b[:, j])
        values[key] = left*(1-weight) + right*weight
    return grid, values


def invert(mass, curve, value):
    # Find the actual bracketing segment, never extrapolate or clip to an edge.
    k = np.where((curve[:-1]-value)*(curve[1:]-value) <= 0)[0]
    roots = np.unique([mass[i] + (mass[i+1]-mass[i])*(value-curve[i]) /
                       (curve[i+1]-curve[i]) for i in k if curve[i+1] != curve[i]])
    if len(roots) != 1:
        raise ValueError(f"Ambiguous or out-of-grid measurement {value}")
    return roots.item()


def photometric_types(mags):
    df = pd.read_csv(DATA / "photometric_sequence.csv.gz")
    single = ~df.multiplesystem_unresolved_in_this_table.str.startswith("Y", na=False)
    df = df.apply(pd.to_numeric, errors="coerce")
    p = df.plx_formula
    ref = df[single & (p > 5) & (p/df.plxerr_formula > 10)
             & df.sptnum_formula.between(6, 18)].copy()
    for b in "JHK":
        ref[b] = ref[b+"_MKO"] + 5*np.log10(ref.plx_formula/100)
    ref["J-K"] = ref.J - ref.K
    types = {}
    for key, x in {**mags, "J-K": mags["J"]-mags["K"]}.items():
        bins = ref.groupby(np.floor(ref.sptnum_formula))[key].agg(["median", "count"])
        bins = bins[bins["count"] >= 5]
        types[key] = np.interp(x, np.maximum.accumulate(bins["median"]), bins.index + .25)
    return types


def masses(obj, meta, infrared, ground, out):
    dm = -5*np.log10(obj.parallax/100)
    uk = {k: v-dm for k, v in ground["mko"].items()}
    tm = {k: v-dm for k, v in infrared["magnitudes"].items()}
    teff = meta["ap_xp"]["teff_espucd"]
    age = meta["group_age_myr"]
    spread = meta["group_age_error_myr"]
    rows = []
    for model, filename in GRIDS.items():
        tables = parse(DATA / filename)
        # BHAC15 has 2MASS bandpasses. For the older CIT models Wonder
        # also compared MKO directly, so these estimates are approximate.
        obs = {"Gaia": {"Teff": teff}, "2MASS": tm}
        if model != "BHAC15":
            obs["UKIRT"] = uk
        for t in [300, age-spread, age, age+spread, 500, 625]:
            grid, curves = relation(tables, t)
            for survey, bands in obs.items():
                for band, value in bands.items():
                    key = band if band == "Teff" else band.lower()
                    mass = invert(grid, curves[key], value)
                    rows.append(dict(model=model, age_myr=t, survey=survey,
                                     band=band, observable=value, mass_msun=mass,
                                     mass_mjup=mass*1047.57,
                                     prediction_at_0_072_msun=np.interp(.072, grid, curves[key])))
    table = pd.DataFrame(rows)
    table.to_csv(out / "masses.csv", index=False)
    nominal = table[table.age_myr == age]
    return dict(age_myr=age, age_error_myr=spread, teff_K=teff,
                teff_error_K=meta["ap_xp"]["teff_espucd_uncertainty"],
                absolute_MKO=uk, mko_subtypes=photometric_types(uk),
                nominal_msun=[nominal.mass_msun.min(), nominal.mass_msun.max()],
                nominal_mjup=[nominal.mass_mjup.min(), nominal.mass_mjup.max()],
                by_model_msun=nominal.groupby("model").mass_msun.agg(["min","max"]).to_dict("index"),
                by_age_msun=table.groupby("age_myr").mass_msun.agg(["min","max"]).to_dict("index"))
