"""Summarize the UKIRT held-out positions and the eight-year displacement."""
import numpy as np
import pandas as pd
from .figures import BG, FG, MUTED, LINE, TEAL, GOLD, panel, plt


def comparison(out, d, summary):
    uk = d[d.survey=="UKIRT"]
    fig = plt.figure(figsize=(13.4,5.7), facecolor=BG)
    fig.text(.043,.885,"Alcor C  /  Eight years of infrared motion",fontsize=22,
             color=FG,weight="bold")
    fig.text(.044,.818,"UKIRT Hemisphere Survey    •    January 2015 to May 2023    •    Smaller errors mean closer agreement",
             color=MUTED,fontsize=12)
    left = panel(fig,[.128,.208,.333,.46],"Position error at each visit")
    right = panel(fig,[.615,.208,.343,.46],"Error in the eight-year shift")
    for ax in [left,right]:
        ax.grid(False)
        ax.grid(axis="x",color=LINE,lw=.8)
        ax.set_ylim(-.56,2.58)
        ax.set_xlabel("Milliarcseconds",fontsize=11,color=MUTED,labelpad=10)
        ax.set_yticks([2,1,0])
    left.set_xlim(0,120)
    left.set_xticks(range(0,121,20))
    left.set_yticklabels([f"{v.year:.0f}   {v.band}" for v in uk.itertuples()],color=FG,fontsize=12)
    for i,v in zip([2,1,0],uk.itertuples()):
        x,y = v.corrected_mas,v.raw_mas
        left.plot([x,y],[i,i],lw=3,color=LINE)
        for val,color in [(x,TEAL),(y,MUTED)]:
            left.scatter(val,i,s=85,color=color,zorder=4)
            left.text(val,i+.21,f"{val:.1f}",ha="center",color=color,weight="bold",fontsize=11)
    right.set_xlim(0,205)
    right.set_xticks(range(0,201,40))
    right.set_yticklabels(["Gaia track\nfor C","Field stars","Fixed offset\nfrom A"],color=FG,fontsize=11)
    shift = np.linalg.norm(summary["primary_rv"]["ukirt_minus_c_motion_mas"][-1])
    drift = pd.read_csv(out/"geometry.csv").fixed_offset_error_2023_mas
    control = pd.read_csv(out/"ukirt_repeatability.csv").shift_error_mas
    right.scatter(shift,2,color=TEAL,s=90,zorder=4)
    right.text(shift+9,2,f"{shift:.1f}",color=TEAL,va="center",weight="bold",fontsize=12)
    right.scatter(control,1+np.random.default_rng(6).uniform(-.13,.13,len(control)),
                  color=MUTED,alpha=.75,s=21)
    right.text(control.max()+7,1,f"Median {control.median():.1f}",color=MUTED,va="center",fontsize=11)
    right.scatter(drift,np.zeros(len(drift)),color=GOLD,s=48,zorder=4)
    right.text(drift.min()-9,0,f"{drift.min():.0f}–{drift.max():.0f}",color=GOLD,ha="right",
               va="center",weight="bold",fontsize=12)
    fig.text(.052,.042,"●  Local correction",color=TEAL,fontsize=11)
    fig.text(.203,.042,"●  Original catalog",color=MUTED,fontsize=11)
    fig.text(.551,.042,"38 field stars held out one at a time    •    7 models of Alcor A",color=MUTED,fontsize=10)
    fig.savefig(out/"ukirt.png",dpi=165,facecolor=BG)
    plt.close(fig)
