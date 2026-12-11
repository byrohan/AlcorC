"""Re-extract J and H by column subtraction and Ks by point symmetry."""
import warnings

import numpy as np
from astropy.io import fits
from astropy.wcs import FITSFixedWarning, WCS
from scipy.ndimage import map_coordinates

from .common import DATA


def image(name):
    img, h = fits.getdata(DATA / (name + ".fits.gz"), header=True)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", FITSFixedWarning)
        return img.astype(float), WCS(h)


def centroid(a, xy):
    for _ in range(6):
        x, y = np.rint(xy).astype(int)
        sub = a[y-3:y+4, x-3:x+4]
        sky = np.nanmedian(np.r_[sub[0], sub[-1], sub[:, 0], sub[:, -1]])
        weight = np.maximum(0, sub - sky)
        if not np.isfinite(weight.sum()) or weight.sum() <= 0:
            raise ValueError("Invalid 2MASS centroid")
        yy, xx = np.mgrid[y-3:y+4, x-3:x+4]
        xy = np.array([np.average(p, weights=weight) for p in (xx, yy)])
    return xy


def magnitude(a, xy, zp):
    c = centroid(a, xy)
    yy, xx = np.indices(a.shape)
    r = np.hypot(xx-c[0], yy-c[1])
    bg = np.nanmedian(a[(r > 6) & (r < 10)])
    flux = (a[r <= 3] - bg).sum()
    if flux <= 0:
        raise ValueError("Nonpositive aperture flux")
    return zp - 2.5*np.log10(flux), c


def subtract_columns(a, xy):
    x, y = np.rint(xy).astype(int)
    t = np.arange(-14, 35)
    ok = abs(t) > 6
    region = np.s_[y-14:y+35, x-14:x+15]
    B = np.vander(t, 4)
    residual = a.copy()
    residual[region] -= B @ np.linalg.lstsq(B[ok], a[region][ok], rcond=None)[0]
    return residual


def subtract_mirror(a, xy, center):
    # Evaluate only the comparison patch during the center search.
    y, x = np.indices(a.shape)
    use = ((abs(x-xy[0]) < 12) & (abs(y-xy[1]) < 12)
           & (np.hypot(x-xy[0], y-xy[1]) > 5))
    ref = a[use]

    def mirror(cx, cy, xx, yy):
        return map_coordinates(a, [2*cy-yy, 2*cx-xx], order=1, cval=np.nan)

    best = None
    for dx in np.arange(-2., 2.01, 0.1):
        for dy in np.arange(-2., 2.01, 0.5):
            cx, cy = center + [dx, dy]
            template = mirror(cx, cy, x[use], y[use])
            B = np.column_stack([template, np.ones(len(ref))])
            scale, zero = np.linalg.lstsq(B, ref, rcond=None)[0]
            loss = np.mean((ref - scale*template - zero)**2)
            if best is None or loss < best[0]:
                best = loss, cx, cy, scale, zero
    _, cx, cy, scale, zero = best
    return a - scale*mirror(cx, cy, x, y) - zero


def propagate(radec, motion, dt):
    return np.asarray(radec) + dt*np.array(motion)/[3.6e6*np.cos(np.deg2rad(radec[1])), 3.6e6]


def measure(obj, meta):
    epoch = meta["2mass_epoch"]
    position = propagate([obj.ra, obj.dec], [obj.pmra, obj.pmdec], epoch-2017.5)
    host = propagate(meta["wonder_mirror_seed_deg"], meta["host_pm"]["Hipparcos"], epoch-1991.25)
    mags, offsets = {}, {}
    for b in "jhk":
        a, w = image(f"2mass_{b}_990403_0410220")
        xy, center = w.all_world2pix([position, host], 0)
        patch = subtract_columns(a, xy) if b != "k" else subtract_mirror(a, xy, center)
        mag, c = magnitude(patch, xy, meta["2mass"][b]["zp_fit"])
        mags[b] = mag
        offsets[b] = c - xy
    return dict(magnitudes=mags, centroid_minus_prediction_px=offsets)
