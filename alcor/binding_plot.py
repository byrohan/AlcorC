"""Sensitivity of escape conditions to the two missing observables."""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.ticker import StrMethodFormatter
from .figures import BG, FG, MUTED, LINE, TEAL, GOLD, panel


def envelope(q, depth):
    """Upper radial speed for negative two-body energy. Zero means no allowed speed."""
    esc2 = q["escape_ceiling_kms"]**2 / np.hypot(1., depth / q["projected_au"])
    return np.sqrt(np.maximum(0., esc2 - q["transverse_kms"]**2))


def binding_plot(out, result):
    models = result["models"]
    depth = np.arange(0., 3601., 5.)
    curves = {name: envelope(v["outer"], depth) for name, v in models.items()}
    pd.DataFrame(dict(depth_au=depth, **curves)).to_csv(out/"rv_limits.csv", index=False)
    fig = plt.figure(figsize=(14, 6.4), facecolor=BG)
    fig.text(.043,.89,"Could Alcor C be gravitationally bound?", color=FG,
             fontsize=24, weight="bold")
    a = panel(fig, [.06,.25,.372,.485], "Speed across the sky")
    a.grid(False)
    a.grid(axis="x", color=LINE, lw=.8)
    a.set_xlim(0,2.65)
    a.set_ylim(-.5, 3.15)
    a.set_yticks([])
    a.set_xlabel("Relative speed (km/s)", color=MUTED, fontsize=11, labelpad=8)
    vt = [v["outer"]["transverse_kms"] for v in models.values()]
    raw = result["uncorrected"]
    for y, value, label, col in [(2.35, raw["transverse_kms"], "Gaia comparison with A", GOLD),
                                  (1.22, max(vt), "After modeling A and B", TEAL),
                                  (.09, raw["escape_ceiling_kms"], "Escape speed at minimum distance", FG)]:
        a.plot([0,value],[y,y], color=col, lw=3, solid_capstyle="butt")
        a.text(0,y+.23,label,color=col,fontsize=11)
        if col == TEAL:
            a.plot([min(vt),max(vt)], [y,y], lw=9, color=col, solid_capstyle="butt")
            a.scatter(vt,[y]*len(vt),color=BG, s=8, zorder=3)
            caption=f"{min(vt):.2f}–{max(vt):.2f}"
        else:
            a.scatter([value],[y],color=col, s=38,zorder=3)
            caption=f"{value:.2f}"
        a.text(value+.08,y,caption,color=col,fontsize=12,weight="bold",va="center")
    b = panel(fig,[.555,.25,.407,.485],"What the missing measurements allow")
    lower, upper = np.min(list(curves.values()),axis=0), np.max(list(curves.values()),axis=0)
    b.fill_between(depth, lower, upper,color=GOLD,alpha=.35,lw=0)
    b.fill_between(depth, 0, lower,color=TEAL,alpha=.24,lw=0)
    b.plot(depth[upper>0],upper[upper>0],color=GOLD,lw=1.8)
    b.plot(depth[lower>0],lower[lower>0],color=TEAL,lw=1.8)
    b.set(xlim=(0,3600),ylim=(0,2.06),xticks=[0,1000,2000,3000],yticks=[0,.5,1,1.5,2])
    b.xaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
    b.set_ylabel("Absolute radial speed difference (km/s)", color=MUTED,labelpad=8,fontsize=11)
    b.set_xlabel("Separation along the line of sight (au)",color=MUTED,labelpad=8,fontsize=11)
    b.text(2130,1.63,"Unbound in all fits",color=FG,fontsize=11,weight="bold")
    b.text(210,.43,"Binding allowed\nin all fits",color=TEAL,fontsize=11,weight="bold")
    b.annotate("Depends on the fit",xy=(2135,.55),xytext=(2450,1.09),fontsize=10.5,
               color=GOLD,arrowprops=dict(arrowstyle="->",color=GOLD))
    fig.text(.06,.06,"Seven inner-orbit fits   /   Assumed total mass of 2.16 solar masses",
             color=MUTED,fontsize=10)
    fig.text(.963,.06,"Colors show the two-body energy limits.",ha="right",
             color=MUTED,fontsize=10)
    fig.savefig(out/"binding.png", dpi=150)
    plt.close(fig)
