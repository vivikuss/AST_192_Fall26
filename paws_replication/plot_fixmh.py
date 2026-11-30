"""Free-[Fe/H] vs fixed-[Fe/H] (--fix-mh) synthesis, against published values.

Only stars whose EW stage ran (so [Fe/H] is fixed at a measured value, not the G2 default).
Hollow = free [Fe/H] (PAWS code default), filled = [Fe/H] fixed at the EW value (BEBOP V Appendix A).
usage: python plot_fixmh.py  -> figures/fixmh_comparison.png  (needs runs_cluster/results_*.csv)
"""
import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
d = pd.concat([pd.read_csv(os.path.join(HERE, "runs_cluster", f"results_{i}.csv")) for i in ("harps", "coralie07")])
d = d[~d.ew_skipped.astype(bool) & (d.eblm != "J0941-31")]
STYLE = {"HARPS": dict(color="#2a78d6", marker="o"), "CORALIE": dict(color="#eb6834", marker="s")}
PARS = [("teff", "Teff (K)", (5400, 7300)), ("logg", "log g", (3.2, 5.2)), ("feh", "[Fe/H]", (-0.8, 0.6))]
INK, MUTED, GRID = "#0b0b0b", "#52514e", "#e6e5e0"

fig, axes = plt.subplots(1, 3, figsize=(13, 4.8))
for ax, (p, lab, lim) in zip(axes, PARS):
    ax.plot(lim, lim, color="#8a8984", lw=1, zorder=1)
    for _, r in d.iterrows():
        st = STYLE[r.instrument]
        x = r[p]
        y0, y1 = r[f"syn_{p}"], r[f"syn_fixmh_{p}"]
        ax.plot([x, x], [y0, y1], color=st["color"], lw=1, alpha=0.5, zorder=2)
        ax.plot(x, y0, st["marker"], ms=7, mfc="white", mec=st["color"], mew=1.5, zorder=3)
        ax.errorbar(x, y1, xerr=r[f"{p}_err"], yerr=r[f"syn_fixmh_{p}_err"] or None, fmt=st["marker"], ms=8,
                    color=st["color"], elinewidth=1, capsize=0, zorder=4)
    lines = []
    for name, sub in (("HARPS", d[d.instrument == "HARPS"]), ("all", d)):
        for tag, t in (("free", "syn"), ("fixed", "syn_fixmh")):
            dd = sub[f"{t}_{p}"] - sub[p]
            f = "{:+.0f}/{:.0f}" if p == "teff" else "{:+.2f}/{:.2f}"
            lines.append(f"{name} (N={len(sub)}) {tag}: " + f.format(dd.mean(), dd.std()))
    ax.text(0.03, 0.97, "offset/scatter\n" + "\n".join(lines), transform=ax.transAxes, va="top", fontsize=7.5, color=MUTED)
    ax.set_xlim(lim); ax.set_ylim(lim)
    ax.set_xlabel(f"Published {lab}", color=MUTED); ax.set_ylabel(f"This work {lab}", color=MUTED)
    ax.grid(color=GRID, lw=0.6); ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.tick_params(colors=MUTED)

h = [plt.Line2D([], [], ls="", marker=STYLE[k]["marker"], ms=8, color=STYLE[k]["color"], label=f"{k}, [Fe/H] fixed at EW value")
     for k in STYLE]
h.append(plt.Line2D([], [], ls="", marker="o", ms=7, mfc="white", mec=MUTED, mew=1.5, label="[Fe/H] free (PAWS code default)"))
h.append(plt.Line2D([], [], color="#8a8984", lw=1, label="1:1"))
fig.legend(handles=h, loc="upper left", bbox_to_anchor=(0.005, 0.915), ncol=4, frameon=False, fontsize=9)
fig.suptitle("PAWS synthesis with [Fe/H] free vs fixed, EBLM benchmarks with a measured EW [Fe/H]",
             x=0.01, y=0.99, ha="left", fontsize=13, color=INK)
fig.text(0.01, 0.01, "Stars whose EW stage was skipped (vsini > 10 km/s) are excluded: fixing [Fe/H] there pins it at the "
         "G2 default (+0.05). J0941-31 excluded (failed fit). Fixed [Fe/H] carries no fit error, so only the published error is shown.",
         fontsize=8, color=MUTED)
fig.tight_layout(rect=(0, 0.04, 1, 0.84))
os.makedirs(os.path.join(HERE, "figures"), exist_ok=True)
out = os.path.join(HERE, "figures", "fixmh_comparison.png")
fig.savefig(out, dpi=200, facecolor="#fcfcfb")
print(out)
