"""Our PAWS [Fe/H] vs the published PAWS values of Freckelton+2024 (BEBOP V), star by star.

Reads the merged table from add_paws_to_table.py (eblm_lit_* columns hold Freckelton's values).
Left: one-to-one plot (ours filled, Nick's ARES+MOOG hollow). Right: ours - Freckelton per star.

    python plot_freckelton.py --table feh_comparison_table_paws.csv --out paws_vs_freckelton.png
"""
import argparse

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

SURF, INK, INK2, GRID, MUTE = '#fcfcfb', '#0b0b0b', '#52514e', '#e4e3df', '#b9b8b3'
OURS, NICK = '#2a78d6', '#8a8984'


def rsig(x):
    x = np.asarray(x)
    return 1.4826 * np.median(np.abs(x - np.median(x))) if len(x) > 1 else np.nan


def stats(diff, err):
    return dict(n=len(diff), med=np.median(diff), mean=np.mean(diff), rs=rsig(diff),
                chi2=np.sum((diff / err) ** 2), within=np.sum(np.abs(diff) <= 2 * err))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--table', default='feh_comparison_table_paws.csv')
    p.add_argument('--out', default='paws_vs_freckelton.png')
    p.add_argument('--ref', default='Freckelton', help='substring of eblm_lit_ref to select')
    a = p.parse_args()

    d = pd.read_csv(a.table)
    f = d[d.eblm_lit_ref.fillna('').str.contains(a.ref) & d.paws_feh.notna()].copy()
    f['ok'] = f.paws_status.eq('ok')
    f['name'] = f.target_id.str.replace('EBLM_', '')
    f['d_ours'] = f.paws_feh - f.eblm_lit_feh
    f['e_ours'] = np.hypot(f.paws_feh_err_total, f.eblm_lit_feh_err)
    f['d_nick'] = f.feh - f.eblm_lit_feh
    f['e_nick'] = np.hypot(f.feh_err, f.eblm_lit_feh_err)
    f = f.sort_values('eblm_lit_feh')

    ref = f.eblm_lit_ref.mode().iloc[0].split(' (via')[0]   # e.g. 'Freckelton+2024 BEBOP V'
    short = ref.split()[0]                                    # e.g. 'Freckelton+2024'
    f['why'] = f.paws_status.str.replace('excluded:', '', regex=False)
    k = f[f.ok]
    S = stats(k.d_ours.values, k.e_ours.values)
    N = stats(k.d_nick.values, k.e_nick.values)
    print(f[['target_id', 'eblm_lit_feh', 'eblm_lit_feh_err', 'paws_feh', 'paws_feh_err_total', 'd_ours',
             'feh', 'd_nick', 'paws_teff', 'teff', 'vbroad', 'paws_status']].to_string(index=False))
    for lab, s in (('PAWS (ours)', S), ('Nick ARES+MOOG', N)):
        print(f'{lab:15s} N={s["n"]}  median {s["med"]:+.3f}  mean {s["mean"]:+.3f}  robust sigma {s["rs"]:.3f}  '
              f'chi2={s["chi2"]:.1f}/{s["n"]}  within 2 sigma: {s["within"]}/{s["n"]}')

    plt.rcParams.update({
        'figure.facecolor': SURF, 'axes.facecolor': SURF, 'savefig.facecolor': SURF,
        'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'text.color': INK, 'xtick.color': INK2,
        'ytick.color': INK2, 'axes.grid': True, 'grid.color': GRID, 'grid.linewidth': 0.8,
        'axes.spines.top': False, 'axes.spines.right': False, 'font.size': 10.5,
        'axes.titlesize': 11.5, 'axes.titleweight': 'bold', 'axes.titlelocation': 'left'})
    fig, (ax, ar) = plt.subplots(1, 2, figsize=(13, max(6.2, 0.2 * len(f) + 1.5)), gridspec_kw=dict(width_ratios=[1.05, 1], wspace=0.28))

    # --- left: one-to-one
    allv = np.r_[f.eblm_lit_feh, f.paws_feh, f.feh]
    lo, hi = np.floor(allv.min() * 10 - 1) / 10, np.ceil(allv.max() * 10 + 1) / 10
    ax.plot([lo, hi], [lo, hi], color=INK2, lw=1.2, zorder=1, label='one-to-one')
    ax.fill_between([lo, hi], [lo - .1, hi - .1], [lo + .1, hi + .1], color=GRID, alpha=0.6, lw=0, zorder=0,
                    label='±0.1 dex')
    ax.errorbar(f.eblm_lit_feh, f.feh, xerr=f.eblm_lit_feh_err, yerr=f.feh_err, fmt='none', ecolor=MUTE,
                elinewidth=1, zorder=2)
    ax.scatter(f.eblm_lit_feh, f.feh, s=46, marker='s', facecolor='none', edgecolor=NICK, lw=1.3, zorder=3,
               label=f"Nick ARES+MOOG (median Δ {N['med']:+.2f}, σ {N['rs']:.2f})")
    for ok, g in f.groupby('ok'):
        ax.errorbar(g.eblm_lit_feh, g.paws_feh, xerr=g.eblm_lit_feh_err, yerr=g.paws_feh_err_total, fmt='none',
                    ecolor=OURS, alpha=0.6, elinewidth=1.2, zorder=4)
        ax.scatter(g.eblm_lit_feh, g.paws_feh, s=58, marker='o', zorder=5, lw=1.4,
                   facecolor=OURS if ok else 'none', edgecolor=SURF if ok else OURS,
                   label=(f"PAWS, this work (median Δ {S['med']:+.2f}, σ {S['rs']:.2f})" if ok
                          else f"PAWS, this work: excluded ({'/'.join(sorted(set(','.join(g.why).split(','))))})"))
    lab_thr = 0 if len(f) <= 15 else 0.25            # many stars: label only the big outliers
    for r in f[f.d_ours.abs() >= lab_thr].itertuples():
        ax.annotate(r.name, (r.eblm_lit_feh, r.paws_feh), xytext=(5, 4), textcoords='offset points', fontsize=7.5,
                    color=INK2)
    ax.set_xlim(lo, hi), ax.set_ylim(lo, hi), ax.set_aspect('equal')
    ax.set_xlabel(f'[Fe/H], {short} (published)')
    ax.set_ylabel('[Fe/H], this work (dex)')
    ax.set_title(f'Our PAWS vs {ref}, same stars')
    ax.legend(loc='lower right', fontsize=8.5, frameon=True, facecolor=SURF, edgecolor=GRID)

    # --- right: per-star difference
    y = np.arange(len(f))
    ar.axvline(0, color=INK2, lw=1.2, zorder=1)
    ar.axvspan(S['med'] - S['rs'], S['med'] + S['rs'], color=OURS, alpha=0.10, lw=0, zorder=0)
    ar.axvline(S['med'], color=OURS, lw=1.4, ls=(0, (5, 3)), zorder=1, label=f"PAWS median {S['med']:+.2f}")
    ar.errorbar(f.d_nick, y - 0.18, xerr=f.e_nick, fmt='s', ms=6, mfc='none', mec=NICK, ecolor=MUTE,
                elinewidth=1, zorder=2, label=f'Nick − {short}')
    for ok, g in f.groupby('ok'):
        yy = y[np.isin(f.index, g.index)] + 0.18
        ar.errorbar(g.d_ours, yy, xerr=g.e_ours, fmt='o', ms=7, mfc=OURS if ok else 'none', mec=OURS,
                    ecolor=OURS, elinewidth=1.2, zorder=3,
                    label=f'PAWS (this work) − {short}' + ('' if ok else f", excluded ({'/'.join(sorted(set(','.join(g.why).split(','))))})"))
    ar.set_yticks(y, [f'{n}  ({t:+.2f})' for n, t in zip(f.name, f.eblm_lit_feh)], fontsize=8.5)
    ar.set_xlabel(f'Δ[Fe/H] vs {short} (dex; bars = both errors combined)')
    ar.set_title(f'Difference per star (sorted by {short} [Fe/H])')
    ar.grid(axis='y', visible=False)
    ar.set_ylim(-0.7, len(f) + 0.9 + 0.06 * len(f))
    ar.legend(loc='upper center', bbox_to_anchor=(0.5, -0.6 / fig.get_figheight()), ncol=2, fontsize=8.5, frameon=False)
    txt = (f"{S['n']} kept stars\nPAWS: χ² = {S['chi2']:.0f} / {S['n']}, {S['within']} within 2σ\n"
           f"Nick: χ² = {N['chi2']:.0f} / {N['n']}, {N['within']} within 2σ")
    ar.text(0.98, 0.985, txt, transform=ar.transAxes, ha='right', va='top', fontsize=8.5,
            bbox=dict(boxstyle='round,pad=0.45', facecolor=SURF, edgecolor=GRID))

    fig.savefig(a.out, dpi=150, bbox_inches='tight')
    print('->', a.out)


if __name__ == '__main__':
    main()
