"""Render the finder chart and diagnostic plots from measured data."""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Circle
from matplotlib import patheffects

from .infrared import image

BG, FG, MUTED, LINE = "#0a1422", "#f2f6fa", "#afc2d6", "#2b3c50"
TEAL, GOLD = "#5be0ce", "#ffb572"


def panel(fig, box, title):
    ax = fig.add_axes(box, facecolor=BG)
    ax.tick_params(colors=MUTED, labelsize=10, length=0, pad=8)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.set_axisbelow(True)
    ax.grid(axis="y", color=LINE, lw=.8)
    ax.set_title(title, color=FG, fontsize=15, weight="bold", loc="left", pad=15)
    return ax


def finder(fig, pair):
    a, wcs = image("ps1_y")
    cmap = LinearSegmentedColormap.from_list("night", [
        "#071120", "#102035", "#254767", "#446184", "#879db4", "#d7e1e7", "#fff9e4"])
    cmap = cmap.with_extremes(bad="#dedfdb")  # Masked pixels in the saturated core
    ax = fig.add_axes([.035, .112, .428, .755])
    ax.imshow(np.arcsinh(a/5800), origin="lower", cmap=cmap, vmin=.05, vmax=5.1)
    ax.set(xlim=(134, 431), ylim=(102, 399))
    ax.axis("off")
    # WCS placement at a representative date of the multi-epoch stack.
    coord = np.array([pair["ra_deg"], pair["dec_deg"]])
    xy = coord + (2012.3-2017.5)*np.array(pair["pm_mas_yr"])/[3.6e6*np.cos(np.deg2rad(coord[1])), 3.6e6]
    x, y = wcs.all_world2pix([xy], 0)[0]
    ax.add_patch(Circle((x, y), 10, fc="none", ec=TEAL, lw=1.5))
    ax.plot([x+10, x+23, x+34], [y+4, y+16, y+16], color=TEAL, lw=1.2)
    edge = [patheffects.withStroke(linewidth=2.5, foreground=BG)]
    ax.text(x+38, y+16, "Alcor C", color=TEAL, fontsize=14, weight="bold", va="center", path_effects=edge)
    ax.text(284, 181, "Alcor", ha="center", fontsize=15, weight="bold", color=BG)
    ax.text(148, 380, "PAN-STARRS1   /   y BAND", weight="bold", fontsize=10, color=FG, path_effects=edge)
    ax.plot([150,190], [120,120], color=FG, lw=2)
    ax.text(170, 126, "10″", ha="center", color=FG, fontsize=11, path_effects=edge)
    ax.text(416, 119, "N ↑    E ←", ha="right", color=FG, fontsize=11, path_effects=edge)


def draw(out, r):
    pair, spec = r["search"], r["spectrum"]
    fig = plt.figure(figsize=(15, 8.5), facecolor=BG)
    fig.text(.035,.91,"Alcor C", fontsize=33, weight="bold", color=FG)
    fig.text(.965,.92, f"{pair['separation_arcsec']:.2f}″ north of Alcor     /     "
             f"{pair['projected_au']:.0f} au projected     /     {pair['distance_pc']:.2f} pc",
             fontsize=15, ha="right", color=TEAL)
    finder(fig, pair)
    d = pd.read_csv(out / "positions.csv")
    ax = panel(fig, [.53,.565,.431,.229], "Motion across the sky")
    t = np.linspace(1998, 2024.5, 350)
    ax.plot(t, (t-2017.5)*r["astrometry"]["pm_mas_yr"][0]/1000,
            lw=2, color=TEAL, label="Gaia fit")
    for label, keep, color, symbol in [
            ("1999–2014", d.in_early_fit, FG, "o"),
            ("UKIRT", d.survey == "UKIRT", GOLD, "D")]:
        p = d[keep]
        ax.errorbar(p.year, p.observed_east_mas/1000, yerr=p.sigma_east_mas/1000,
                    fmt=symbol, color=color, ms=5, mec=BG, mew=.6, lw=1.1, label=label)
    ax.set(xticks=np.arange(2000, 2025, 5), xlim=(1997.8,2025), ylim=(-3,1.2), yticks=[-3,-2,-1,0])
    ax.set_ylabel("East offset (arcsec)", color=MUTED, labelpad=7, fontsize=11)
    ax.legend(loc="upper left", ncol=3, frameon=False, labelcolor=FG, handlelength=1.3,
              columnspacing=1.3, borderaxespad=0, fontsize=10)
    ax.text(1,.027,"Year", transform=ax.transAxes, color=MUTED, ha="right", fontsize=10)
    ax = panel(fig, [.53,.165,.431,.239], "Which spectrum fits?")
    s = pd.read_csv(out / "spectrum.csv").query("fitted")
    norm = s.flux[s.wavelength_nm.between(880,940)].median()
    ax.fill_between(s.wavelength_nm, (s.flux-s.error)/norm, (s.flux+s.error)/norm,
                    color=FG, alpha=.18, lw=0)
    ax.plot(s.wavelength_nm, s.flux/norm, lw=1.5, color=FG, label="Gaia RP")
    ax.plot(s.wavelength_nm, s.best/norm, lw=2, color=TEAL, label=spec["best_type"]+" dwarf")
    ax.plot(s.wavelength_nm, s.best_M/norm, lw=1.6, ls="--", color=GOLD, label="Best M dwarf")
    ax.set_xlim(700,1000)
    ax.set_ylim(0, 1.35*max(s.flux/norm))
    ax.set_yticks([0,.5,1,1.5])
    ax.set_ylabel("Relative flux", color=MUTED, labelpad=7, fontsize=11)
    ax.set_xlabel("Wavelength (nm)", color=MUTED, fontsize=11, labelpad=6)
    ax.legend(loc="upper left", frameon=False, labelcolor=FG, ncol=3,
              columnspacing=1.4, borderaxespad=0, fontsize=10, handlelength=1.5)
    fig.text(.035,.042, "Gaia DR4   /   2MASS   /   SDSS   /   Pan-STARRS1   /   UKIRT", color=MUTED, fontsize=10)
    fig.text(.965,.042, "Astra    •    Reproduction of Rohan’s Wonder analysis", ha="right", color=MUTED, fontsize=10)
    fig.savefig(out / "Alcor-C.png", dpi=144)
    plt.close(fig)
    diagnostics(out, r)


def diagnostics(out, r):
    fig = plt.figure(figsize=(15, 5.4), facecolor=BG)
    a = panel(fig, [.072, .205, .392, .62], "Distance from Gaia’s scan measurements")
    scans = pd.read_csv(out / "scans.csv").query("used")
    a.scatter(scans.factor, scans.parallax_signal_mas, s=12, color=TEAL, alpha=.36, lw=0)
    x = np.array([-.76, .76])
    p = r["astrometry"]
    a.plot(x, x*p["parallax_mas"], lw=2, color=FG)
    a.set(xlim=(-.82,.82), ylim=(-42,42), xticks=np.linspace(-.8,.8,5))
    a.set_xlabel("Along-scan parallax factor", color=MUTED, labelpad=10)
    a.set_ylabel("Position after motion removal (mas)", color=MUTED, labelpad=9)
    a.text(.03,.9,f"Slope   {p['parallax_mas']:.2f} ± {p['formal_error_mas']:.2f} mas",
           transform=a.transAxes, fontsize=12, weight="bold", color=FG)
    b = panel(fig, [.566,.205,.397,.62], "How age changes the mass estimate")
    table = pd.read_csv(out / "masses.csv")
    b.axhline(.072*1047.57, ls="--", color=MUTED, lw=1)
    b.text(297, 76.6, "Reference hydrogen-burning limit", color=MUTED, fontsize=10)
    b.axvspan(391, 437, color="white", alpha=.075)
    for model, col, marker in zip(["BHAC15","DUSTY00","COND03"], [FG, GOLD, TEAL], ["o","s","D"]):
        data = table[table.model == model]
        limits = data.groupby("age_myr").mass_mjup.agg(["min","max"])
        b.fill_between(limits.index, limits["min"], limits["max"], alpha=.13, color=col)
        temp = data[data.band == "Teff"]
        b.plot(temp.age_myr, temp.mass_mjup, lw=2, color=col, label=model, marker=marker, ms=5)
    b.set(xticks=[300, 414, 500, 625], xlim=(288,637), ylim=(36,81), yticks=[40,50,60,70])
    b.set_xlabel("Assumed age (million years)", color=MUTED, labelpad=10)
    b.set_ylabel("Mass (Jupiter masses)", color=MUTED, labelpad=9)
    b.legend(frameon=False, labelcolor=FG, ncol=3, loc="lower right", fontsize=10)
    fig.savefig(out / "checks.png", dpi=130)
    plt.close(fig)
