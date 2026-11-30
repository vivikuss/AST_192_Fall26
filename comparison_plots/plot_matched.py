"""HJ hosts vs EBLM primaries at matched Teff and line broadening (vbroad).

The EBLM sample is hotter and broader-lined than the HJ sample (the CORALIE-only EBLMs especially), so the raw
HJ - EBLM [Fe/H] difference mixes metallicity with sample composition. This script removes that in three ways:

  matched   each EBLM is paired with the nearest HJ host within a caliper (|dTeff| <= --cal-teff K and
            |d ln vbroad| <= --cal-lnv) (with replacement); EBLMs with no HJ inside the caliper are dropped.
            Delta = median [Fe/H] of matched HJ - median of matched EBLM.
  strata    Teff x vbroad cells; Delta per cell (>= 3 stars of each) combined with weights n_H n_E / (n_H + n_E).
  regress   OLS  [Fe/H] = a + Delta * isHJ + b (Teff - 6000)/100 + c ln(vbroad).

Errors are bootstrap (resampling stars, or matched pairs). Input: feh_comparison_table_paws.csv from
add_paws_to_table.py (paws_feh is instrument-offset corrected; vbroad and sample come from Nick's table).

    python plot_matched.py --table feh_comparison_table_paws.csv --out hj_eblm_matched.png
"""
import argparse

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

SURF, INK, INK2, GRID, MUTE = '#fcfcfb', '#0b0b0b', '#52514e', '#e4e3df', '#b9b8b3'
COL = {'HJ': '#eb6834', 'EBLM': '#2a78d6'}
MARK = {'HJ': 'o', 'EBLM': 's'}
TBINS = [5300, 5700, 6000, 6300, 6700]
VBINS = [0, 6, 10, 15, 100]


def load(path, col):
    d = pd.read_csv(path)
    d = d[d.paws_status.eq('ok') & d['sample'].isin(['HJ', 'EBLM']) & d[col].notna() & d.paws_teff.notna()
          & d.vbroad.gt(0)].copy()
    ins = d.paws_instruments.fillna('')
    d['coralie_only'] = ins.str.contains('CORALIE') & ~ins.str.contains('HARPS|SOPHIE|UVES|FEROS|ESPRESSO')
    return pd.DataFrame(dict(target=d.target_id, sample=d['sample'], teff=d.paws_teff, vb=d.vbroad,
                             feh=d[col], coralie_only=d.coralie_only)).reset_index(drop=True)


def raw(d, rng, nb):
    h, e = d.feh[d['sample'] == 'HJ'].values, d.feh[d['sample'] == 'EBLM'].values
    b = [np.median(rng.choice(h, len(h))) - np.median(rng.choice(e, len(e))) for _ in range(nb)]
    return np.median(h) - np.median(e), np.std(b), len(h), len(e)


def match(d, cal_t, cal_v):
    """Nearest HJ for every EBLM inside the caliper box; returns (eblm_idx, hj_idx). cal=None ignores that axis."""
    H, E = d[d['sample'] == 'HJ'], d[d['sample'] == 'EBLM']
    ht, hv = H.teff.values, np.log(H.vb.values)
    ei, hi = [], []
    for i, r in E.iterrows():
        dt, dv = ht - r.teff, hv - np.log(r.vb)
        ok = np.ones(len(H), bool)
        dist = np.zeros(len(H))
        if cal_t:
            ok &= np.abs(dt) <= cal_t
            dist += (dt / cal_t) ** 2
        if cal_v:
            ok &= np.abs(dv) <= cal_v
            dist += (dv / cal_v) ** 2
        if ok.any():
            j = np.flatnonzero(ok)[np.argmin(dist[ok])]
            ei.append(i), hi.append(H.index[j])
    return np.array(ei), np.array(hi)


def matched(d, rng, nb, cal_t, cal_v):
    ei, hi = match(d, cal_t, cal_v)
    fe, fh = d.feh.loc[ei].values, d.feh.loc[hi].values
    b = []
    for _ in range(nb):
        k = rng.integers(0, len(ei), len(ei))
        b.append(np.median(fh[k]) - np.median(fe[k]))
    return np.median(fh) - np.median(fe), np.std(b), len(set(hi)), len(ei), ei, hi


def strata_est(d):
    d = d.assign(tb=pd.cut(d.teff, TBINS), vbb=pd.cut(d.vb, VBINS))
    num = den = 0.0
    cells = []
    for (tb, vb), g in d.groupby(['tb', 'vbb'], observed=True):
        h, e = g.feh[g['sample'] == 'HJ'], g.feh[g['sample'] == 'EBLM']
        if len(h) >= 3 and len(e) >= 3:
            w = len(h) * len(e) / (len(h) + len(e))
            num += w * (h.median() - e.median())
            den += w
            cells.append((tb, vb, len(h), len(e), h.median() - e.median()))
    return (num / den if den else np.nan), cells


def strata(d, rng, nb):
    est, cells = strata_est(d)
    b = [strata_est(d.sample(len(d), replace=True, random_state=int(rng.integers(1 << 30))))[0] for _ in range(nb)]
    used = sum(c[2] for c in cells), sum(c[3] for c in cells)
    return est, np.nanstd(b), used[0], used[1], cells


def regress_est(d):
    X = np.c_[np.ones(len(d)), (d['sample'] == 'HJ').astype(float), (d.teff - 6000) / 100, np.log(d.vb)]
    return np.linalg.lstsq(X, d.feh.values, rcond=None)[0]


def regress(d, rng, nb):
    c = regress_est(d)
    b = [regress_est(d.sample(len(d), replace=True, random_state=int(rng.integers(1 << 30))))[1] for _ in range(nb)]
    return c[1], np.std(b), (d['sample'] == 'HJ').sum(), (d['sample'] == 'EBLM').sum(), c


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--table', default='feh_comparison_table_paws.csv')
    p.add_argument('--out', default='hj_eblm_matched.png')
    p.add_argument('--col', default='paws_feh', help="[Fe/H] column (paws_feh, paws_fixteff_feh, or Nick's feh)")
    p.add_argument('--cal-teff', type=float, default=150, help='Teff caliper, K (default 150)')
    p.add_argument('--cal-lnv', type=float, default=0.2, help='ln vbroad caliper (default 0.2, i.e. about 20%%)')
    p.add_argument('--nboot', type=int, default=2000)
    a = p.parse_args()
    rng = np.random.default_rng(1)
    d = load(a.table, a.col)
    nb = a.nboot

    # ---- estimates
    rows = []

    def add(label, group, res):
        rows.append(dict(label=label, group=group, delta=res[0], err=res[1], nH=res[2], nE=res[3]))

    add('raw medians', 'all stars', raw(d, rng, nb))
    add('Teff matched', 'all stars', matched(d, rng, nb, a.cal_teff, None)[:4])
    add('vbroad matched', 'all stars', matched(d, rng, nb, None, a.cal_lnv)[:4])
    M = matched(d, rng, nb, a.cal_teff, a.cal_lnv)
    add('Teff + vbroad matched', 'all stars', M[:4])
    S = strata(d, rng, nb // 4)
    add('Teff x vbroad strata', 'all stars', S[:4])
    G = regress(d, rng, nb // 4)
    add('regression on Teff, ln vbroad', 'all stars', G[:4])
    dn = d[~(d.coralie_only & (d['sample'] == 'EBLM'))].reset_index(drop=True)
    add('raw medians', 'no CORALIE-only EBLMs', raw(dn, rng, nb))
    add('Teff + vbroad matched', 'no CORALIE-only EBLMs', matched(dn, rng, nb, a.cal_teff, a.cal_lnv)[:4])
    ds = d[d.vb < 10].reset_index(drop=True)
    add('raw medians', 'vbroad < 10 km/s only', raw(ds, rng, nb))
    add('Teff + vbroad matched', 'vbroad < 10 km/s only', matched(ds, rng, nb, a.cal_teff, a.cal_lnv)[:4])
    # WASP-discovered hot Jupiters only: same survey (WASP photometry) that found the EBLMs
    wasp = d.target.astype(str).str.upper().str.startswith('WASP')
    dw = d[(d['sample'] == 'EBLM') | wasp].reset_index(drop=True)
    dx = d[(d['sample'] == 'EBLM') | ((d['sample'] == 'HJ') & ~wasp)].reset_index(drop=True)
    add('raw medians', 'WASP hot Jupiter hosts only', raw(dw, rng, nb))
    add('Teff + vbroad matched', 'WASP hot Jupiter hosts only', matched(dw, rng, nb, a.cal_teff, a.cal_lnv)[:4])
    add('Teff x vbroad strata', 'WASP hot Jupiter hosts only', strata(dw, rng, nb // 4)[:4])
    add('regression on Teff, ln vbroad', 'WASP hot Jupiter hosts only', regress(dw, rng, nb // 4)[:4])
    add('raw medians', 'non-WASP hot Jupiter hosts', raw(dx, rng, nb))
    h_w, h_x = d.feh[wasp], d.feh[(d['sample'] == 'HJ') & ~wasp]
    print(f'WASP HJ hosts N={len(h_w)} median {h_w.median():+.3f};  non-WASP HJ hosts N={len(h_x)} median '
          f'{h_x.median():+.3f};  EBLM median {d.feh[d["sample"] == "EBLM"].median():+.3f}')
    R = pd.DataFrame(rows)
    pd.set_option('display.width', 200)
    print(R.round(3).to_string(index=False))
    print(f'regression: [Fe/H] = {G[4][0]:+.3f} + {G[4][1]:+.3f} isHJ + {G[4][2]:+.3f} (Teff-6000)/100 '
          f'+ {G[4][3]:+.3f} ln vbroad')
    print('strata cells used (Teff bin, vbroad bin, N HJ, N EBLM, Delta):')
    for c in S[4]:
        print(f'   {str(c[0]):14s} {str(c[1]):12s} {c[2]:4d} {c[3]:4d}  {c[4]:+.3f}')
    ei, hi = M[4], M[5]
    nE_all = (d['sample'] == 'EBLM').sum()
    print(f'Teff+vbroad matching: {len(ei)}/{nE_all} EBLMs matched to {len(set(hi))} distinct HJ hosts; '
          f'median |dTeff| {np.median(np.abs(d.teff.loc[ei].values - d.teff.loc[hi].values)):.0f} K, '
          f'median vbroad ratio {np.median(d.vb.loc[hi].values / d.vb.loc[ei].values):.2f}')
    R.to_csv(a.out.rsplit('.', 1)[0] + '_estimates.csv', index=False)

    # ---- figure
    plt.rcParams.update({
        'figure.facecolor': SURF, 'axes.facecolor': SURF, 'savefig.facecolor': SURF,
        'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'text.color': INK, 'xtick.color': INK2,
        'ytick.color': INK2, 'axes.grid': True, 'grid.color': GRID, 'grid.linewidth': 0.8,
        'axes.spines.top': False, 'axes.spines.right': False, 'font.size': 10,
        'axes.titlesize': 11, 'axes.titleweight': 'bold', 'axes.titlelocation': 'left'})
    fig, (a1, a2, a3) = plt.subplots(1, 3, figsize=(17, 7.8), gridspec_kw=dict(width_ratios=[1.1, 1, 1.25], wspace=0.3))

    # (a) composition: Teff vs vbroad
    um = np.setdiff1d(d.index[d['sample'] == 'EBLM'], ei)
    for s in ('HJ', 'EBLM'):
        g = d[d['sample'] == s]
        a1.scatter(g.teff, g.vb, s=22, marker=MARK[s], facecolor=COL[s], edgecolor=SURF, lw=0.5, alpha=0.75,
                   label=f'{"Hot Jupiter hosts" if s == "HJ" else "EBLM primaries"} (N={len(g)})', zorder=3)
    a1.scatter(d.teff.loc[um], d.vb.loc[um], s=46, marker='s', facecolor='none', edgecolor=INK, lw=1.0, zorder=4,
               label=f'EBLM with no HJ match (N={len(um)})')
    a1.set_yscale('log')
    a1.set_yticks([2, 3, 5, 10, 20, 40], ['2', '3', '5', '10', '20', '40'])
    a1.set_xlabel('PAWS Teff (K)')
    a1.set_ylabel('line broadening, vbroad (km/s)')
    a1.set_title('(a) The two samples differ in Teff and broadening')
    a1.legend(loc='upper left', fontsize=8.5, frameon=True, facecolor=SURF, edgecolor=GRID)

    # (b) [Fe/H] distributions before / after matching
    bins = np.arange(-0.8, 0.62, 0.05)
    for s, vals_raw, vals_m in (('HJ', d.feh[d['sample'] == 'HJ'], d.feh.loc[hi]),
                                ('EBLM', d.feh[d['sample'] == 'EBLM'], d.feh.loc[ei])):
        a2.hist(vals_m, bins=bins, histtype='stepfilled', color=COL[s], alpha=0.25, density=True)
        a2.hist(vals_m, bins=bins, histtype='step', color=COL[s], lw=1.8, density=True,
                label=f'{s}, matched: median {np.median(vals_m):+.2f}')
        a2.hist(vals_raw, bins=bins, histtype='step', color=COL[s], lw=1.1, ls=(0, (3, 2)), density=True,
                label=f'{s}, all: median {np.median(vals_raw):+.2f}')
        a2.axvline(np.median(vals_m), color=COL[s], lw=1.6)
    a2.set_xlabel('[Fe/H] (dex, PAWS, offsets applied)')
    a2.set_ylabel('fraction of stars (density)')
    a2.set_title('(b) [Fe/H] after Teff + vbroad matching')
    a2.legend(loc='upper left', fontsize=8.5, frameon=True, facecolor=SURF, edgecolor=GRID, title_fontsize=8.5,
               title=f'{len(ei)} EBLMs paired with {len(set(hi))} HJ hosts\n'
                     f'(|ΔTeff| ≤ {a.cal_teff:.0f} K, vbroad within {100 * (np.exp(a.cal_lnv) - 1):.0f}%)')

    # (c) forest plot of every estimate
    y = np.arange(len(R))[::-1].astype(float)
    groups = R.group.tolist()
    for k in range(1, len(R)):          # small gap between groups
        if groups[k] != groups[k - 1]:
            y[k:] -= 1.0
    raw0 = R.delta.iloc[0]
    a3.axvline(0, color=INK2, lw=1.1)
    a3.axvline(raw0, color=MUTE, lw=1.1, ls=(0, (4, 3)))
    for yi, r in zip(y, R.itertuples()):
        main = r.label == 'Teff + vbroad matched'
        a3.errorbar(r.delta, yi, xerr=r.err, fmt='D' if main else 'o', ms=8 if main else 6,
                    color=INK if main else INK2, mfc=INK if main else SURF, elinewidth=1.4, capsize=0, zorder=3)
        a3.text(r.delta + r.err + 0.012, yi, f'{r.delta:+.2f} ± {r.err:.2f}   ({r.nH} HJ / {r.nE} EBLM)',
                va='center', fontsize=8.3, color=INK2)
    a3.set_yticks(y, [f'{r.label}' for r in R.itertuples()], fontsize=8.8)
    for g in dict.fromkeys(groups):
        yy = y[[i for i, x in enumerate(groups) if x == g]]
        a3.text(-0.005, yy.max() + 0.7, g, transform=a3.get_yaxis_transform(), ha='right', fontsize=8.8,
                fontweight='bold', color=INK)
    a3.set_xlim(-0.02, max(R.delta + R.err) + 0.17)
    a3.set_ylim(y.min() - 0.7, y.max() + 1.0)
    a3.grid(axis='y', visible=False)
    a3.set_xlabel('HJ − EBLM median [Fe/H] (dex; bars = bootstrap 1σ)')
    a3.set_title('(c) The HJ − EBLM difference survives matching')

    fig.suptitle('Hot Jupiter hosts vs EBLM primaries at matched Teff and line broadening (PAWS, offsets applied)',
                 x=0.06, ha='left', fontsize=12.5, fontweight='bold', y=1.0)
    fig.savefig(a.out, dpi=150, bbox_inches='tight')
    print('->', a.out)


if __name__ == '__main__':
    main()
