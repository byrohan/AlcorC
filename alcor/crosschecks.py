"""Tests using the neighborhood, repeated spectra, and a second age estimate."""
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.table import Table

from .astrometry import observations
from .common import DATA
from .models import GRIDS, parse, relation, invert
from .spectra import scores, subtype


def neighborhood(a, c, folder, out):
    d = pd.read_csv(folder/"gaia_nearby.csv", dtype={"source_id":str})
    positions = SkyCoord(d.ra,d.dec,unit="deg")
    host = SkyCoord(a.ra,a.dec,unit="deg")
    d["from_a_deg"] = host.separation(positions).deg
    d["from_center_deg"] = SkyCoord(201.3074,54.9878,unit="deg").separation(positions).deg
    d["dmu"] = np.hypot(d.pmra-117,d.pmdec+20)
    d["in_system_region"] = d.source_id.isin(
        [a.name,c.name,"1563590510627624064","1563590579347125632"])
    same = d[d.parallax.between(38,43.5) & (d.dmu < 20)].sort_values("from_a_deg")
    same.to_csv(out/"nearby_matches.csv",index=False)
    sep = same.loc[same.source_id == c.name,"from_a_deg"].item()
    results = {}
    for radius in [5,10,12]:
        inner = same[same.from_center_deg <= radius]
        others = inner[~inner.in_system_region]
        ratio = (np.sin(np.deg2rad(sep)/2)/np.sin(np.deg2rad(radius)/2))**2
        results[str(radius)] = dict(all_matches=len(inner), beyond_four=len(others),
                                    expected_excluding_four=len(others)*ratio,
                                    expected_excluding_a=(len(inner)-1)*ratio)
    return dict(rows=len(d), by_radius_deg=results,
                nearest_other_deg=same.loc[~same.in_system_region,"from_a_deg"].min())


def epoch_spectra(c, folder, out):
    t = Table.read(folder/"EPOCH_SPECTRUM_XP.ecsv", format="ascii.ecsv")
    if str(t.meta["source_id"]) != c.name:
        raise ValueError("Wrong XP target")
    angles = observations(c.name).groupby("transit").angle.median().to_dict()
    grid = np.arange(4.,54.)
    rows, samples = [], []
    for r in t:
        x,y = r["rp_pseudo_wavelength"],r["rp_flux"]
        if len(y) != 60 or len(r["rp_masked_samples"]):
            continue
        if not (np.all(np.diff(x)>0) and np.all(np.isfinite(y))
                and x[0] <= grid[0] and x[-1] >= grid[-1]):
            continue
        samples.append(np.interp(grid,x,y))
        rows.append((int(r["transit_id"]),r["rp_obs_time"],angles.get(int(r["transit_id"]),np.nan),
                     np.sum(y,dtype=float),r["rp_ccd_proc_flags"]))
    d = pd.DataFrame(rows,columns=["transit","day","angle_rad","sum_rp","processing_flags"])
    d.to_csv(out/"rp_epochs.csv",index=False)
    flux = np.array(samples)
    stacks = {"pseudo_wavelength":grid}
    result = dict(rows=len(t), complete=len(d), matched_angles=d.angle_rad.notna().sum(),
                  max_over_median=d.sum_rp.max()/d.sum_rp.median())
    time = d.day.to_numpy()
    sine = np.sin(d.angle_rad.to_numpy())
    total = d.sum_rp.to_numpy()
    # Median stack each group before normalizing. Do not average a few
    # extremely high flux transits into the spectrum.
    for label,x,cut in [("time",time,np.median(time)), ("direction",sine,0.),
                        ("total",total,np.median(total))]:
        parts = []
        for i,m in enumerate([x<cut,x>=cut]):
            f = np.median(flux[m],axis=0)
            f -= np.median(f[grid<=9])
            f /= np.median(f[(grid>=37)&(grid<=44)])
            stacks[label+str(i)] = f
            parts.append(f)
        result[label] = dict(counts=[(x<cut).sum(),(x>=cut).sum()],
                             correlation=np.corrcoef(*parts)[0,1],
                             rms_fraction_of_plateau=np.sqrt(np.mean((parts[0]-parts[1])**2)))
    pd.DataFrame(stacks).to_csv(out/"rp_stacks.csv",index=False)
    return result


def template_tests(c, out):
    with np.load(DATA/"spectra.npz") as f:
        if str(f["target_id"].item()) != c.name:
            raise ValueError("Wrong XP mean")
        w, flux, err = f["wave"], f["target_flux"][0], f["target_err"][0]
        library, errors = f["templates_flux"], f["templates_err"]
        ref = pd.read_csv(DATA/"types.csv").set_index("source_id").loc[f["templates_id"]]
    snr = np.nanmedian((library/errors)[:,(w>800)&(w<950)],axis=1)
    use = snr >= 15
    full = (w>=700)&(w<=1000)
    rank = np.argsort(scores(flux,err,library[use],full)[0])
    rows = []
    for n in [0,1,3,5]:
        mask = use.copy()
        mask[np.flatnonzero(use)[rank[:n]]] = False
        for left in [None,700,760,820,880,940]:
            wave = full.copy()
            if left is not None:
                stop = left+60 if left<940 else 1001
                wave &= (w<left) | (w>=stop)
            cost = scores(flux,err,library[mask],wave)[0]
            types = ref[mask].subtype.to_numpy()
            rows.append(dict(drop_top=n,omit_start_nm=left,templates=mask.sum(),
                             best=ref[mask].iloc[cost.argmin()].optical,
                             subtype=subtype(types,cost),best_m_score_ratio=cost[types<10].min()/cost.min()))
    tests = pd.DataFrame(rows)
    tests.to_csv(out/"spectrum_tests.csv",index=False)
    return dict(cases=len(tests),winners=tests.best.value_counts().to_dict(),
                min_m_score_ratio=tests.best_m_score_ratio.min())


def age_test(c, meta, tm, uk, out):
    # Independent UMa population age from Sheffler et al. (2026).
    shift = 5*np.log10(c.parallax/100)
    temp = meta["ap_xp"]["teff_espucd"]
    rows = []
    for name, file in GRIDS.items():
        tables = parse(DATA/file)
        inputs = {"2MASS":tm,"Gaia":{"Teff":temp}}
        if name != "BHAC15":
            inputs["UKIRT"] = uk
        for age in [384,418,450]:
            grid,curves = relation(tables, age)
            for survey,bands in inputs.items():
                for key, value in bands.items():
                    band = key if key=="Teff" else key.lower()
                    value = value if key=="Teff" else value+shift
                    m = invert(grid,curves[band],value)
                    rows.append(dict(model=name,age_myr=age,survey=survey,band=band,
                                     value=value,mass_mjup=m*1047.57))
    d = pd.DataFrame(rows)
    d.to_csv(out/"age_test.csv",index=False)
    return {str(age): [g.mass_mjup.min(),g.mass_mjup.max()] for age,g in d.groupby("age_myr")}
