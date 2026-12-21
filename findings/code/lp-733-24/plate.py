"""Draw the two near-twin tests for the published OpenOrbit geometry."""
from pathlib import Path
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import twins

def plot(path):
    ink, teal, gold = "#142f41", "#007875", "#bc5423"
    plt.rcParams.update({"font.size": 12, "text.color": ink, "axes.labelcolor": ink,
        "xtick.color": ink, "ytick.color": ink, "axes.spines.top": False,
        "axes.spines.right": False, "axes.edgecolor": "#92aeb3", "axes.labelpad": 6})
    fig, (a, b) = plt.subplots(2, 1, figsize=(7.8, 8.25))
    fig.subplots_adjust(top=.848, left=.14, right=.965, bottom=.089, hspace=.65)
    for ax in (a, b):
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#dae5e7", linewidth=.85)
        ax.tick_params(length=0, pad=6)
    fig.text(.055, .952, "LP 733-24    /    GAIA DR4", weight="bold", color=teal, size=12)
    handles = [Line2D([], [], marker='o', ls="none", color=teal, label="Observed"),
               Line2D([], [], color=gold, ls="--", lw=2.4, label="Near-twin model")]
    fig.legend(handles=handles, frameon=False, ncol=2, loc='upper right',
               bbox_to_anchor=(.975, .987), handletextpad=.5, columnspacing=1.4)
    a.set_title("A   Image sharpness across 70 scans", loc="left", pad=12, weight="bold")
    x, y = twins.crossings(True)
    z = np.linspace(0,110,400)
    a.axvspan(70,110,color="#edf6f5")
    a.plot(z, twins.attenuation(z), "--", color=gold, lw=2.4)
    a.scatter(x, y, color=teal, edgecolor="white", lw=.55, s=38, zorder=3)
    a.set(xlim=(0,110), ylim=(.52,1.06), yticks=[.6,.7,.8,.9,1.],
          ylabel="Relative Fourier amplitude", xlabel="Predicted separation along scan (mas)")
    a.text(3,.58,"Median above 70 mas\n0.993 observed   /   0.685 predicted",
           size=11.5, linespacing=1.45)
    b.set_title("B   Calcium line in 10 high-split spectra", loc="left", pad=12, weight="bold")
    c = twins.calcium("plus", True)
    u = c.velocity_kms.to_numpy()
    h, e = c.twin.to_numpy(), c.twin_err.to_numpy()
    b.fill_between(u, h-e,h+e,color=gold,alpha=.14,lw=0)
    b.plot(u,h,"--",color=gold,lw=2.4)
    b.errorbar(u,c.high,yerr=c.high_err,fmt="o-",color=teal,ms=5.5,lw=1.55,capsize=2.5)
    b.set(xlim=(-72,72), ylim=(.45,1.07), xticks=np.arange(-60,70,20),
          xlabel="Velocity relative to line center (km/s)", ylabel="Normalized flux")
    b.text(-69,.487,"Ca II   866 nm",size=11.5)
    fig.savefig(path,dpi=122,facecolor="white")

if __name__ == "__main__":
    plot(Path(sys.argv[1]) if len(sys.argv) > 1 else Path("test.png"))
