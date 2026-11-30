"""Plot PAWS replication progress: our values vs published (BEBOP V / EBLM XIV).

Top row: final synthesis results (in-progress fits shown hollow, latest iteration from stdout.log).
Bottom row: EW-stage values (initial guesses), showing the hot/high-logg bias.
usage: python plot_progress.py  -> figures/progress.png
"""
import os
import re

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REF = pd.read_csv(os.path.join(HERE, "reference", "published_paws_eblm14_table3.csv")).set_index("eblm")
# Prefer the cluster results (all 14 benchmarks) when they have been copied back
_C = os.path.join(HERE, "runs_cluster")
RUNS = ({"HARPS": os.path.join(_C, "harps"), "CORALIE": os.path.join(_C, "coralie07")} if os.path.isdir(_C) else
        {"HARPS": os.path.join(HERE, "runs", "harps_v2"), "CORALIE": os.path.join(HERE, "runs", "coralie07")})
RMS_FAIL = 0.1  # synthesis fit rms above this = failed fit (normal fits have rms 0.02-0.06)
STYLE = {"HARPS": dict(color="#2a78d6", marker="o"), "CORALIE": dict(color="#eb6834", marker="s")}
PARS = [("teff", "Teff (K)", (5400, 7300)), ("logg", "log g", (3.2, 5.2)), ("feh", "[Fe/H]", (-0.8, 0.6))]
ISPEC = {"teff": "teff", "logg": "logg", "feh": "MH"}


def read_params(path):
    if not os.path.exists(path):
        return None
    d = pd.read_csv(path).set_index("Parameter")
    return {k: (d.loc[v, "Value"], d.loc[v, "Errors"]) for k, v in ISPEC.items()}


def latest_iteration(log):
    """Parameters of the last completed iteration of an unfinished synthesis run."""
    if not os.path.exists(log):
        return None
    txt = open(log).read()
    blocks = re.split(r"^Iter\s+(\d+)", txt, flags=re.M)
    if len(blocks) < 3:
        return None
    last = blocks[-1]
    vals = {k: float(re.search(rf"^\s*{v} = ([-\d.eE+]+)", last, re.M).group(1)) for k, v in ISPEC.items()}
    return {k: (v, np.nan) for k, v in vals.items()}, int(blocks[-2])


rows = []
failed = []
for inst, root in RUNS.items():
    for star in sorted(os.listdir(root)):
        d = os.path.join(root, star)
        if star not in REF.index:
            continue
        syn = read_params(os.path.join(d, "params_synth_pipeline.csv"))
        state = "final"
        if syn is None:
            li = latest_iteration(os.path.join(d, "stdout.log"))
            syn, state = (li[0], f"stopped at iter {li[1]}/6") if li and li[1] >= 4 else (None, None)
        ew = read_params(os.path.join(d, "params.csv"))
        st_path = os.path.join(d, "status_synth_pipeline.csv")
        if syn is not None and os.path.exists(st_path):
            stt = dict(pd.read_csv(st_path).values)
            if float(stt.get("rms", 0)) > RMS_FAIL:
                failed.append(f"{star} (rms {float(stt['rms']):.2f})")
                syn = None
        rows.append(dict(star=star, inst=inst, syn=syn, state=state, ew=ew))


pub_err = {"teff": "teff_err", "logg": "logg_err", "feh": "feh_err"}
unfinished = [f"{r['star']} {r['state']}" for r in rows if r["syn"] and r["state"] != "final"]


def draw_panel(ax, stage, p, lab, lim):
    ax.plot(lim, lim, color="#8a8984", lw=1, zorder=1)
    for row in rows:
        v = row[stage]
        if v is None:
            continue
        if stage == "ew" and abs(v["teff"][0] - 5700) < 1 and abs(v["logg"][0] - 4.0) < 1e-6:
            continue  # EW skipped (vsini > 10): default G2 guess, not a measurement
        x, xe = REF.loc[row["star"], p], REF.loc[row["star"], pub_err[p]]
        y, ye = v[p]
        st = STYLE[row["inst"]]
        hollow = stage == "syn" and row["state"] != "final"
        ax.errorbar(x, y, xerr=xe if np.isfinite(xe) else None, yerr=ye if np.isfinite(ye) else None,
                    fmt=st["marker"], ms=8, color=st["color"], mfc="white" if hollow else st["color"],
                    mec=st["color"], mew=2, elinewidth=1, capsize=0, zorder=3)
    if stage == "syn":
        # per-instrument summary instead of per-star labels (13+ points overlap)
        lines = []
        for inst in STYLE:
            d = [row["syn"][p][0] - REF.loc[row["star"], p] for row in rows
                 if row["inst"] == inst and row["syn"] is not None and row["state"] == "final"]
            if d:
                fmt = "{:+.0f}" if p == "teff" else "{:+.2f}"
                sfmt = "{:.0f}" if p == "teff" else "{:.2f}"
                lines.append(f"{inst} (N={len(d)}): offset {fmt.format(np.mean(d))}, scatter {sfmt.format(np.std(d, ddof=1) if len(d) > 1 else 0)}")
        ax.text(0.03, 0.97, "\n".join(lines), transform=ax.transAxes, va="top", fontsize=8, color="#52514e")
    ax.set_xlim(lim); ax.set_ylim(lim)
    ax.set_xlabel(f"Published {lab}", color="#52514e")
    ax.set_ylabel(f"This work {lab}", color="#52514e")
    ax.grid(color="#e6e5e0", lw=0.6); ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.tick_params(colors="#52514e")


def legend_handles():
    h = [plt.Line2D([], [], ls="", marker=STYLE[k]["marker"], ms=8, color=STYLE[k]["color"], label=k) for k in STYLE]
    if unfinished:
        h.append(plt.Line2D([], [], ls="", marker="o", ms=8, mfc="white", mec="#52514e", mew=2,
                            label="unfinished fit (last iteration)"))
    h.append(plt.Line2D([], [], color="#8a8984", lw=1, label="1:1"))
    return h


UNF_NOTE = (f"* Unfinished: {', '.join(unfinished)} (last completed iteration). " if unfinished else "") +            (f"Failed fit omitted: {', '.join(failed)}. " if failed else "")
ERR_NOTE = "Published errors from BEBOP V / EBLM XIV; our errors from iSpec (+100 K added to Teff in quadrature)."
os.makedirs(os.path.join(HERE, "figures"), exist_ok=True)

# --- Figure 1: both stages ---
fig, axes = plt.subplots(2, 3, figsize=(13, 8.4))
for r, (stage, title) in enumerate([("syn", "Full spectral fit (synthesis)"), ("ew", "First stage (EW): starting guesses")]):
    for c, (p, lab, lim) in enumerate(PARS):
        draw_panel(axes[r, c], stage, p, lab, lim)
    axes[r, 0].set_title(title, loc="left", fontsize=12, fontweight="bold", color="#0b0b0b")
axes[1, 1].axhline(5.0, color="#8a8984", lw=0.8, ls="--")
axes[1, 1].text(3.25, 5.03, "logg upper limit", fontsize=8, color="#52514e")
fig.legend(handles=legend_handles(), loc="upper left", bbox_to_anchor=(0.005, 0.955), ncol=4, frameon=False, fontsize=9)
fig.suptitle("PAWS replication on EBLM benchmarks: this work vs published (BEBOP V, EBLM XIV)",
             x=0.01, y=0.995, ha="left", fontsize=13, color="#0b0b0b")
fig.text(0.01, 0.005, "EW panels: 6 HARPS + 1 CORALIE star; stars whose EW stage was skipped (vsini estimate > 10 km/s) "
         "are omitted. " + UNF_NOTE + "\n" + ERR_NOTE, fontsize=8, color="#52514e")
fig.tight_layout(rect=(0, 0.035, 1, 0.92))
out = os.path.join(HERE, "figures", "progress.png")
fig.savefig(out, dpi=150, facecolor="#fcfcfb")
print(out)

# --- Figure 2: full spectral fit only (for copying into notes/slides) ---
fig2, ax2 = plt.subplots(1, 3, figsize=(13, 4.6))
for c, (p, lab, lim) in enumerate(PARS):
    draw_panel(ax2[c], "syn", p, lab, lim)
fig2.legend(handles=legend_handles(), loc="upper left", bbox_to_anchor=(0.005, 0.915), ncol=4, frameon=False, fontsize=9)
fig2.suptitle("PAWS full spectral fit on EBLM benchmarks: this work vs published (BEBOP V, EBLM XIV)",
              x=0.01, y=0.99, ha="left", fontsize=13, color="#0b0b0b")
fig2.text(0.01, 0.01, UNF_NOTE + ERR_NOTE, fontsize=8, color="#52514e")
fig2.tight_layout(rect=(0, 0.04, 1, 0.84))
out2 = os.path.join(HERE, "figures", "progress_synthesis.png")
fig2.savefig(out2, dpi=200, facecolor="#fcfcfb")
print(out2)
for row in rows:
    if row["syn"]:
        print(row["star"], row["inst"], row["state"], {k: round(v[0], 2) for k, v in row["syn"].items()})
