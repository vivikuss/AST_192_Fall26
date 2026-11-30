"""Teff vs [Fe/H] for every star in a PAWS full run: hot Jupiter hosts vs EBLM primaries.

Reads the per-co-add CSV written by paws_replication/nick/collect_results.py (e.g. $PROOT/paws_results_full.csv).
Co-adds whose qflag contains any of --drop (default EDGE,HOT,COOL: fits PAWS gets wrong) are excluded.
Each star is the mean of its kept co-adds; a star with none kept is drawn as a gray "excluded" point.

    python plot_teff_feh.py --csv $PROOT/paws_results_full.csv \
        --nick $D/results/metallicity_final.csv --out $PROOT/teff_feh_full.png

Prints, and writes <out>_stars.csv, plus a robustness table: the HJ - EBLM median difference
(bootstrap error) for several choices of which flags to drop.
"""
import argparse

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

SURF, INK, INK2, GRID, MUTE = '#fcfcfb', '#0b0b0b', '#52514e', '#e4e3df', '#b9b8b3'
COL = {'HJ': '#eb6834', 'EBLM': '#2a78d6'}          # HJ orange, EBLM blue
MARK = {'HJ': 'o', 'EBLM': 's'}
LAB = {'HJ': 'Hot Jupiter hosts', 'EBLM': 'EBLM primaries'}
ALLFLAGS = ['EDGE', 'HOT', 'COOL', 'ITERCAP', 'LOWSNR', 'EWSKIP', 'RMS']


def load(path):
    df = pd.read_csv(path)
    df = df[df['mode'].isin(['synth', 'P', 'PE', 'E']) & df.feh.notna() & df.teff.notna()].copy()
    df['qflag'] = (df['qflag'] if 'qflag' in df else pd.Series('', index=df.index)).fillna('').astype(str)
    return df[df['sample'].isin(['HJ', 'EBLM'])]


def per_star(df, drop):
    """One row per star: mean over co-adds without any of the `drop` flags (kept=False if none survive)."""
    bad = df.qflag.apply(lambda q: any(f in q.split(',') for f in drop))
    rows = []
    for t, g in df.groupby('target'):
        keep = g[~bad.loc[g.index]]
        use = keep if len(keep) else g
        rows.append(dict(target=t, sample=g['sample'].iloc[0], teff=use.teff.mean(), feh=use.feh.mean(),
                         n_coadd=len(use), kept=len(keep) > 0,
                         flags=','.join(sorted(set(','.join(g.qflag).split(',')) - {''}))))
    return pd.DataFrame(rows)


def table_stars(path, drop, col='paws_feh'):
    """One row per star from add_paws_to_table.py output (instrument offsets already applied).

    kept: paws_status == ok when drop is EDGE,HOT,COOL. Otherwise the table only stores, per star, the
    union of co-add flags (paws_flags) and the flags that excluded it (paws_status), so a star is kept
    when none of its excluding flags is in `drop` and, for flags beyond EDGE/HOT/COOL, none of its flags.
    """
    d = pd.read_csv(path)
    d = d[d['sample'].isin(['HJ', 'EBLM']) & d[col].notna() & d.paws_teff.notna()]
    excl = d.paws_status.fillna('').str.replace('excluded:', '', regex=False).replace('ok', '')
    fl = d.paws_flags.fillna('').astype(str)

    def hit(s, fs):
        return any(f in s.split(',') for f in fs)
    base = [f for f in drop if f in ('EDGE', 'HOT', 'COOL')]
    extra = [f for f in drop if f not in ('EDGE', 'HOT', 'COOL')]
    kept = ~excl.apply(lambda s: hit(s, base)) & ~fl.apply(lambda s: hit(s, extra))
    return pd.DataFrame(dict(target=d.target_id.values, sample=d['sample'].values, teff=d.paws_teff.values,
                             feh=d[col].values, feh_nick=d.feh.values, kept=kept.values, flags=fl.values,
                             instruments=d.paws_instruments.values))


def med_diff(st, rng, nboot=5000):
    h = st.loc[st.kept & (st['sample'] == 'HJ'), 'feh'].values
    e = st.loc[st.kept & (st['sample'] == 'EBLM'), 'feh'].values
    b = [np.median(rng.choice(h, len(h))) - np.median(rng.choice(e, len(e))) for _ in range(nboot)]
    return dict(nH=len(h), nE=len(e), mH=np.median(h), mE=np.median(e), d=np.median(h) - np.median(e),
                sd=np.std(b), dmean=h.mean() - e.mean(),
                sH=np.std([np.median(rng.choice(h, len(h))) for _ in range(2000)]),
                sE=np.std([np.median(rng.choice(e, len(e))) for _ in range(2000)]))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--csv', help='per-co-add results CSV from collect_results.py')
    p.add_argument('--table', help='feh_comparison_table_paws.csv from add_paws_to_table.py (one row per star, '
                                   'instrument offsets applied); use instead of --csv')
    p.add_argument('--out', default='teff_feh_full.png')
    p.add_argument('--drop', default='EDGE,HOT,COOL', help='flags that exclude a co-add (default EDGE,HOT,COOL)')
    p.add_argument('--nick', help="Nick's metallicity_final.csv: adds his HJ-EBLM difference on the same stars")
    p.add_argument('--label', default='PAWS (free Teff, log g fixed to TIC)', help='pipeline description')
    a = p.parse_args()
    drop = [f for f in a.drop.split(',') if f]
    rng = np.random.default_rng(0)

    if not (a.csv or a.table):
        p.error('give --csv or --table')
    if a.table:
        st = table_stars(a.table, drop)
    else:
        df = load(a.csv)
        st = per_star(df, drop)
    st.to_csv(a.out.rsplit('.', 1)[0] + '_stars.csv', index=False)
    R = med_diff(st, rng)

    # robustness: the same number for other choices of excluded flags
    choices = [('nothing', []), ('EDGE,HOT', ['EDGE', 'HOT']), ('EDGE,HOT,COOL', ['EDGE', 'HOT', 'COOL']),
               ('every flag', ALLFLAGS)]
    rob = []
    print(f'{"flags dropped":16s} {"N HJ":>5s} {"N EBLM":>6s}  median diff        mean diff')
    for lab, fl in choices:
        r = med_diff(table_stars(a.table, fl) if a.table else per_star(df, fl), rng, 2000)
        rob.append(r['d'])
        print(f'{lab:16s} {r["nH"]:5d} {r["nE"]:6d}  {r["d"]:+.3f} +/- {r["sd"]:.3f}   {r["dmean"]:+.3f}')

    nick_txt = ''
    if a.table:
        rf = med_diff(table_stars(a.table, drop, 'paws_fixteff_feh'), rng, 2000)
        print(f'{"fixed Teff (TIC)":16s} {rf["nH"]:5d} {rf["nE"]:6d}  {rf["d"]:+.3f} +/- {rf["sd"]:.3f}   {rf["dmean"]:+.3f}')
        rob.append(rf['d'])
        m = st[st.kept & st.feh_nick.notna()]
        rn = med_diff(m.assign(feh=m.feh_nick), rng)
        nick_txt = f'\nNick ARES+MOOG, same {rn["nH"] + rn["nE"]} stars:  {rn["d"]:+.2f} ± {rn["sd"]:.2f}'
        print(f'Nick on the same stars ({rn["nH"]} HJ, {rn["nE"]} EBLM): median diff {rn["d"]:+.3f} +/- {rn["sd"]:.3f}')
    elif a.nick:
        nk = pd.read_csv(a.nick)
        nk['target'] = nk['target_id'].astype(str).str.replace(' ', '_').str.replace('/', '_')
        m = st[st.kept].merge(nk[['target', 'feh']].rename(columns={'feh': 'feh_nick'}), on='target')
        m = m[m.feh_nick.notna()]
        mm = m.assign(feh=m.feh_nick)
        rn = med_diff(mm, rng)
        nick_txt = f'\nNick, same {rn["nH"] + rn["nE"]} stars:  {rn["d"]:+.2f} ± {rn["sd"]:.2f}'
        print(f'Nick on the same stars ({rn["nH"]} HJ, {rn["nE"]} EBLM): median diff {rn["d"]:+.3f} +/- {rn["sd"]:.3f}')

    plt.rcParams.update({
        'figure.facecolor': SURF, 'axes.facecolor': SURF, 'savefig.facecolor': SURF,
        'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'text.color': INK, 'xtick.color': INK2,
        'ytick.color': INK2, 'axes.grid': True, 'grid.color': GRID, 'grid.linewidth': 0.8,
        'axes.spines.top': False, 'axes.spines.right': False, 'font.size': 10.5,
        'axes.titlesize': 11.5, 'axes.titleweight': 'bold', 'axes.titlelocation': 'left'})
    fig, (ax, axh) = plt.subplots(1, 2, figsize=(12.5, 6.8), sharey=True,
                                  gridspec_kw=dict(width_ratios=[4, 1.15], wspace=0.04))

    # excluded stars: context only, gray
    

    
    bins = np.arange(-1.3, 0.62, 0.05)
    for s in ('EBLM', 'HJ'):
        ex = st[~st.kept & (st['sample'] == s)]
        g = st[st.kept & (st['sample'] == s)]
        c = COL[s]

        ax.scatter(ex.teff, ex.feh, s=26, marker=MARK[s], facecolor='none', edgecolor=MUTE, linewidth=1.0, zorder=2,
               label=f'{LAB[s]}, excluded ({"/".join(drop)}), N={len(ex)}')

        ax.scatter(g.teff, g.feh, s=34, marker=MARK[s], facecolor=c, edgecolor=SURF, linewidth=0.8, alpha=0.85,
                   zorder=3, label=f'{LAB[s]}, N={len(g)}, median {(R["mH"] if s == "HJ" else R["mE"]):+.2f}')
        med, sm = (R['mH'], R['sH']) if s == 'HJ' else (R['mE'], R['sE'])
        ax.axhline(med, color=c, lw=1.4, ls=(0, (5, 3)), zorder=1)
        axh.hist(g.feh, bins=bins, orientation='horizontal', histtype='stepfilled', color=c, alpha=0.22,
                 density=True)
        axh.hist(g.feh, bins=bins, orientation='horizontal', histtype='step', color=c, lw=1.8, density=True)
        axh.axhspan(med - sm, med + sm, color=c, alpha=0.35, lw=0)
        axh.axhline(med, color=c, lw=1.8)

    # bracket showing the median difference, just outside the histogram panel
    tr = axh.get_yaxis_transform()
    axh.annotate('', xy=(1.04, R['mH']), xytext=(1.04, R['mE']), xycoords=tr, textcoords=tr,
                 arrowprops=dict(arrowstyle='<->', color=INK, lw=1.5, shrinkA=0, shrinkB=0), annotation_clip=False)
    axh.text(1.08, (R['mH'] + R['mE']) / 2, f'Δ = {R["d"]:+.2f}\n± {R["sd"]:.2f} dex', transform=tr,
             ha='left', va='center', fontsize=10.5, fontweight='bold', color=INK, clip_on=False)
    ax.plot([], [], color=INK2, lw=1.4, ls=(0, (5, 3)), label='sample median')
    ax.legend(loc='lower left', fontsize=9, frameon=True, facecolor=SURF, edgecolor=GRID)
    txt = (f'HJ − EBLM, median [Fe/H]\n'
           f'PAWS:  {R["d"]:+.2f} ± {R["sd"]:.2f} dex (bootstrap)' + nick_txt +
           f'\nother exclusion choices{" / fixed Teff" if a.table else ""}: {min(rob):+.2f} to {max(rob):+.2f}')
    off = st[st.feh < -0.85]   # off-scale stars (y axis starts at -0.85): listed in the box instead of plotted
    if len(off):
        txt += '\nbelow the axis: ' + ', '.join(f'{r.target.replace("_", " ")} ({r.sample}) {r.feh:+.2f}'
                                               for r in off.itertuples())
    ax.text(0.99, 0.02, txt, transform=ax.transAxes, ha='right', va='bottom', fontsize=9.5, color=INK,
            bbox=dict(boxstyle='round,pad=0.5', facecolor=SURF, edgecolor=GRID), zorder=5)

    ax.set_xlabel('Effective temperature, Teff (K)')
    ax.set_ylabel('[Fe/H] (dex)')
    ax.set_title(f'Hot Jupiter hosts are more metal-rich than EBLM primaries\n{a.label}', fontsize=11.5)
    axh.set_title('[Fe/H] distribution', fontsize=11)
    axh.set_xlabel('fraction of stars\n(band = ±1σ on median)', fontsize=9.5)
    axh.tick_params(labelleft=False)
    axh.set_xticks([])
    axh.grid(axis='x', visible=False)
    ylo = -0.85
    ax.set_ylim(ylo, max(0.6, st.feh.max() + 0.05))

    fig.savefig(a.out, dpi=150, bbox_inches='tight')
    print(f'{len(st)} stars, {st.kept.sum()} kept ({R["nH"]} HJ, {R["nE"]} EBLM) -> {a.out}')
    print(f'HJ median {R["mH"]:+.3f}  EBLM median {R["mE"]:+.3f}  diff {R["d"]:+.3f} +/- {R["sd"]:.3f}  '
          f'(mean diff {R["dmean"]:+.3f})')


if __name__ == '__main__':
    main()
