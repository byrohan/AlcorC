"""Find the nearest bright neighbor of each unmatched source before reading target files."""
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord

from .common import DATA


def read(name):
    return pd.read_csv(DATA / f"{name}.csv.gz", low_memory=False,
                       dtype={"source_id": str, "dr3_source_id": str})


def search(out):
    dr4 = read("dr4").set_index("source_id")
    nearby = dr4[(dr4.parallax > 40) & (dr4.parallax_over_error > 8)]
    clean = nearby[nearby.unreliable_astrometry.eq(False)].copy()
    links = read("links")
    dr3 = read("dr3").set_index("source_id")
    if not dr4.index.is_unique or not dr3.index.is_unique:
        raise ValueError("Duplicate Gaia IDs in the source tables")
    if not links.dr3_source_id.isin(dr3.index).all():
        raise ValueError("Missing DR3 rows would mimic absent parallaxes")
    if not clean.index.isin(links.source_id).all():
        raise ValueError("The packed DR3 neighborhood is incomplete")
    known = links.loc[links.dr3_source_id.map(dr3.parallax).notna(), "source_id"]
    new = clean[~clean.index.isin(known)].copy()
    hits = read("simbad").query("sep_arcsec <= 20").sort_values("sep_arcsec")
    # Preserve ties (e.g. nu Oct and nu Oct b have identical coordinates).
    near = hits[hits.sep_arcsec == hits.groupby("source_id").sep_arcsec.transform("min")]
    new["simbad"] = near.groupby("source_id").main_id.agg(lambda x: " | ".join(sorted(x)))
    new.sort_values("parallax", ascending=False).to_csv(out / "new_parallaxes.csv")
    unknown = new[new.simbad.isna()].copy()
    bright = read("bright").query("phot_g_mean_mag < 7 and parallax > 8").reset_index(drop=True)
    coords = SkyCoord(unknown.ra, unknown.dec, unit="deg")
    stars = SkyCoord(bright.ra, bright.dec, unit="deg")
    ix, sep, _ = coords.match_to_catalog_sky(stars)
    unknown["nearest_bright_id"] = bright.source_id.to_numpy()[ix]
    unknown["sep_arcsec"] = sep.arcsec
    unknown["pa_deg"] = stars[ix].position_angle(coords).deg
    unknown["delta_parallax_sigma"] = (
        (unknown.parallax - bright.parallax.to_numpy()[ix]) /
        np.hypot(unknown.parallax_error, bright.parallax_error.to_numpy()[ix]))
    ranked = unknown.sort_values("sep_arcsec")
    ranked.to_csv(out / "shortlist.csv")
    # Ranking uses angular distance only. The parallax and motion comparisons
    # are diagnostic and the name is assigned outside this function.
    obj = ranked.iloc[0]
    host = bright.set_index("source_id").loc[obj.nearest_bright_id]
    dist = 1000 / obj.parallax
    counts = dict(census=len(dr4), nearby=len(nearby), reliable=len(clean),
                  no_dr3_parallax=len(new), no_simbad=len(unknown), bright=len(bright))
    result = dict(counts=counts, source_id=obj.name, nearest_bright_id=host.name,
                  ra_deg=obj.ra, dec_deg=obj.dec, position_angle_deg=obj.pa_deg,
                  separation_arcsec=obj.sep_arcsec, projected_au=obj.sep_arcsec * dist,
                  distance_pc=dist, absolute_G=obj.phot_g_mean_mag + 5*np.log10(obj.parallax/100),
                  ruwe=obj.ruwe, parallax_mas=[obj.parallax, obj.parallax_error],
                  host_parallax_mas=[host.parallax, host.parallax_error],
                  difference_sigma=obj.delta_parallax_sigma, pm_mas_yr=[obj.pmra, obj.pmdec],
                  host_pm_mas_yr=[host.pmra, host.pmdec])
    return obj, host, result
