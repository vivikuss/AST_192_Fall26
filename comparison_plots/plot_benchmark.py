"""Benchmark comparison figures: ZASPE vs PAWS vs Nick vs literature, 11 benchmark stars.

The values below are copied from the cluster outputs pasted into the 2026-11-10/16 session:
  ZASPE  quick mode (P), benchmark run 'benchP', per-star means over instruments
  PAWS   free Teff, fixed TIC log g (runs/ and runs_it15/; identical except WASP-14 SOPHIE)
  Nick   metallicity_final.csv 'feh' (zero-point calibrated)
  lit    cal_feh, else paws_lit_feh, else st_met (same precedence as make_bench.py)
To regenerate from the CSVs on Pax instead, see the README in this folder.
"""
import os

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.abspath(__file__))

# star, sample, ZASPE feh, ZASPE Teff, PAWS feh, PAWS Teff, Nick feh, lit feh, TIC Teff, PAWS flagged (K dwarf)
STARS = [
    ("EBLM J0608-59", "EBLM", -0.110, 6096, -0.027, 6067, 0.015, -0.177, 5723, False),
    ("EBLM J0723+79", "EBLM", -0.040, 6202, -0.005, 6175, 0.020, -0.053, 6049, False),
    ("EBLM J1705+55", "EBLM", -0.390, 6004, -0.496, 5781, -0.399, -0.150, 5714, False),
    ("EBLM J2046+06", "EBLM", -0.070, 6359, -0.041, 6349, 0.014, 0.000, 6256, False),
    ("HD 189733", "HJ", -0.035, 5162, 0.105, 5209, -0.030, -0.080, 5023, True),
    ("HD 209458", "HJ", 0.000, 6225, 0.032, 6172, 0.113, 0.040, 6052, False),
    ("WASP-14", "HJ", -0.125, 6687, -0.336, 6168, -0.108, -0.100, 6458, False),
    ("WASP-18", "HJ", 0.105, 6420, 0.152, 6416, 0.227, 0.220, 6226, False),
    ("WASP-35", "HJ", 0.000, 6295, -0.096, 6027, 0.099, -0.060, 6072, False),
    ("WASP-43", "HJ", 0.035, 4216, 0.317, 4666, np.nan, np.nan, 4124, True),
    ("ups And", "HJ", 0.120, 6274, 0.145, 6287, 0.249, 0.200, 6106, False),
]
names = [s[0] for s in STARS]
sample = np.array([s[1] for s in STARS])
fz, tz, fp, tp, fn, fl, tt = (np.array([s[i] for s in STARS], float) for i in range(2, 9))
flag = np.array([s[9] for s in STARS])

# summary medians from collect_results.py (unflagged co-adds for PAWS)
SUMMARY = {  # config: (vs Nick feh, vs cal_feh, vs st_met)
    "ZASPE": (-0.092, -0.040, -0.006),
    "PAWS, free Teff": (-0.081, -0.048, 0.043),
    "PAWS, Teff = TIC": (-0.152, -0.072, -0.055),
}

# reference palette (dataviz skill), light mode; first three slots validate all-pairs
SURF, INK, INK2, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#e4e3df"
C_Z, C_P, C_N = "#2a78d6", "#eb6834", "#1baf7a"   # ZASPE blue, PAWS orange, Nick aqua
LIT = INK                                          # literature: neutral ink, open marker
MS = 8

plt.rcParams.update({
    "figure.facecolor": SURF, "axes.facecolor": SURF, "savefig.facecolor": SURF,
    "axes.edgecolor": INK2, "axes.labelcolor": INK, "text.color": INK,
    "xtick.color": INK2, "ytick.color": INK2, "axes.grid": True, "grid.color": GRID,
    "grid.linewidth": 0.8, "axes.spines.top": False, "axes.spines.right": False,
    "font.size": 10, "axes.titlesize": 11, "axes.titleweight": "bold", "axes.titlelocation": "left",
    "lines.linewidth": 2,
})


def mk(ax, x, y, color, marker, label=None, hollow=None, **kw):
    """Markers with a 2px surface ring; hollow where flagged."""
    hollow = np.zeros(len(x), bool) if hollow is None else np.asarray(hollow)
    labelled = False
    for h in (False, True):
        m = hollow == h
        if m.any():
            ax.scatter(np.asarray(x)[m], np.asarray(y)[m], s=MS ** 2, marker=marker, zorder=3,
                       facecolor=SURF if h else color, edgecolor=color if h else SURF,
                       linewidth=1.8 if h else 1.2, label=None if labelled else label, **kw)
            labelled = True


fig, axs = plt.subplots(2, 2, figsize=(13, 10.5))

# --- A: per-star [Fe/H] -------------------------------------------------------------------------
ax = axs[0, 0]
order = np.lexsort((np.nan_to_num(fz), sample == "HJ"))[::-1]
y = np.arange(len(order))
for yy, i in zip(y, order):
    vals = [v for v in (fz[i], fp[i], fn[i], fl[i]) if np.isfinite(v)]
    ax.plot([min(vals), max(vals)], [yy, yy], color=GRID, lw=2, zorder=1)
mk(ax, fl[order], y, LIT, "D", "Literature", hollow=np.ones(len(y), bool))
mk(ax, fn[order], y, C_N, "^", "Nick (calibrated)")
mk(ax, fp[order], y, C_P, "s", "PAWS (open = flagged K dwarf)", hollow=flag[order])
mk(ax, fz[order], y, C_Z, "o", "ZASPE")
ax.set_yticks(y, [names[i] for i in order])
nE = int((sample == "EBLM").sum())
ax.axhline(len(order) - nE - 0.5, color=INK2, lw=0.8, ls=(0, (3, 3)))
ax.text(0.99, len(order) - 0.6, "EBLM", ha="right", va="top", color=INK2, transform=ax.get_yaxis_transform())
ax.text(0.99, len(order) - nE - 0.9, "Hot Jupiter hosts", ha="right", va="top", color=INK2,
        transform=ax.get_yaxis_transform())
ax.set_xlabel("[Fe/H] (dex)")
ax.set_title("A  [Fe/H] per benchmark star")
ax.grid(axis="y", visible=False)
ax.legend(loc="lower left", fontsize=8.5, frameon=False)

# --- B: pipeline vs literature ------------------------------------------------------------------
ax = axs[0, 1]
lim = (-0.6, 0.4)
ax.plot(lim, lim, color=INK2, lw=1, zorder=1)
ok = np.isfinite(fl)
mk(ax, fl[ok], fz[ok], C_Z, "o", "ZASPE")
mk(ax, fl[ok], fp[ok], C_P, "s", "PAWS", hollow=flag[ok])
mk(ax, fl[ok], fn[ok], C_N, "^", "Nick")
for lab, idx in (("J1705+55", 2), ("WASP-14", 6)):
    ax.annotate(lab, (fl[idx], min(fz[idx], fp[idx], fn[idx])), xytext=(6, -4),
                textcoords="offset points", color=INK2, fontsize=8.5)
ax.set_xlim(lim), ax.set_ylim(lim), ax.set_aspect("equal")
ax.set_xlabel("Literature [Fe/H] (dex)"), ax.set_ylabel("Pipeline [Fe/H] (dex)")
ax.set_title("B  Pipelines vs literature (line = 1:1)")
ax.legend(loc="upper left", fontsize=8.5, frameon=False)

# --- C: Teff drives the ZASPE-PAWS difference ---------------------------------------------------
ax = axs[1, 0]
dT, dF = tz - tp, fz - fp
fgk = ~flag
mk(ax, dT[fgk], dF[fgk], C_Z, "o", "FGK stars")
mk(ax, dT[flag], dF[flag], C_Z, "o", "K dwarfs (PAWS flagged)", hollow=np.ones(flag.sum(), bool))
slope, icpt = np.polyfit(dT[fgk], dF[fgk], 1)
xx = np.array([-500, 560])
ax.plot(xx, slope * xx + icpt, color=INK2, lw=1.2, ls=(0, (4, 3)), zorder=1, label=f"linear fit to FGK stars:\n"
        f"{100 * slope:+.3f} dex per 100 K")
offsets = {"J1705+55": (-62, 6), "WASP-35": (8, -10), "WASP-14": (-52, 8), "HD 189733": (9, 2),
           "WASP-43": (9, 2)}
for i in range(len(names)):
    short = names[i].replace("EBLM ", "")
    if short in offsets:
        ax.annotate(short, (dT[i], dF[i]), xytext=offsets[short], textcoords="offset points",
                    color=INK2, fontsize=8.5)
ax.axhline(0, color=INK2, lw=0.8), ax.axvline(0, color=INK2, lw=0.8)
ax.set_xlabel("ΔTeff, ZASPE − PAWS (K)"), ax.set_ylabel("Δ[Fe/H], ZASPE − PAWS (dex)")
ax.set_title("C  Pipeline disagreement tracks Teff")
ax.legend(loc="upper left", fontsize=8.5, frameon=False)

# --- D: summary offsets -------------------------------------------------------------------------
ax = axs[1, 1]
refs = ["vs Nick (calibrated)", "vs literature (cal_feh)", "vs literature (st_met)"]
cfg_style = {"ZASPE": (C_Z, "o"), "PAWS, free Teff": (C_P, "s"), "PAWS, Teff = TIC": (C_P, "D")}
yb = np.arange(len(refs))[::-1]
for k, (cfg, vals) in enumerate(SUMMARY.items()):
    c, m = cfg_style[cfg]
    off = (k - 1) * 0.22
    mk(ax, vals, yb + off, c, m, cfg, hollow=np.full(3, cfg == "PAWS, Teff = TIC"))
    for v, yy in zip(vals, yb + off):
        ax.text(v, yy + 0.09, f"{v:+.2f}", ha="center", va="bottom", fontsize=8, color=INK2)
ax.axvline(0, color=INK2, lw=1)
ax.axvspan(-0.05, 0.05, color=GRID, alpha=0.6, zorder=0, lw=0)
ax.text(0, -0.75, "±0.05 dex", ha="center", color=INK2, fontsize=8.5)
ax.set_yticks(yb, refs), ax.set_ylim(-0.9, 2.5), ax.set_xlim(-0.2, 0.12)
ax.grid(axis="y", visible=False)
ax.set_xlabel("Median Δ[Fe/H], pipeline − reference (dex)")
ax.set_title("D  Median offsets (PAWS: K dwarfs excluded)")
ax.legend(loc="lower left", fontsize=8.5, frameon=False)

fig.suptitle("ZASPE, PAWS and Nick's pipeline on the 11-star benchmark (27 co-adds, log g fixed to TIC)",
             x=0.01, ha="left", fontsize=13, fontweight="bold")
fig.tight_layout(rect=(0, 0, 1, 0.97))
out = os.path.join(HERE, "benchmark_comparison.png")
fig.savefig(out, dpi=150)
print(out, f"FGK slope {100 * slope:+.3f} dex/100K")
