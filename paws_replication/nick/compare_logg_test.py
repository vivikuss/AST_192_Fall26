#!/usr/bin/env python3
"""Compare the four log g test configurations against published PAWS, co-add by co-add.

  A  runs_full                         log g fixed (TIC), Teff free       (the full run)
  B  runs_lgtest_freelogg              log g free,        Teff free       (like upstream PAWS)
  C  runs_lgtest_pubteff               log g fixed (TIC), Teff = published
  D  runs_lgtest_pubteff_freelogg      log g free,        Teff = published

Reading it: if B moves toward the published values, fixing log g was the cause. If C does, Teff was.
D checks what is left when both are matched to the published setup.
E is A refitted on Nick's wider coadd_ew co-adds over 445-680 nm (the published PAWS window is 420-680 nm).

    python compare_logg_test.py --proot $PROOT --pub paws_replication/reference/published_paws_sophie_he.csv \
        --out $PROOT/logg_test.csv

[Fe/H] is compared raw (no SOPHIE_HE instrument offset), since published PAWS applies none.
"""
import argparse
import glob
import os
import re
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # collect_results.py sits next to this file
from collect_results import read_run_paws  # noqa: E402

CONFIGS = [('A', 'runs_full', 'log g TIC, Teff free'),
           ('B', 'runs_lgtest_freelogg', 'log g free, Teff free'),
           ('C', 'runs_lgtest_pubteff', 'log g TIC, Teff = pub'),
           ('D', 'runs_lgtest_pubteff_freelogg', 'log g free, Teff = pub'),
           ('E', 'runs_lgtest_wide', 'as A, 445-680 nm (coadd_ew)')]


def star(s):
    return re.sub(r'^EBLM[ _]?', '', str(s).strip()).replace(' ', '').replace('_', '')


def rsig(x):
    x = pd.Series(x).dropna()
    return 1.4826 * np.median(np.abs(x - x.median())) if len(x) > 1 else np.nan


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--proot', default=os.environ.get('PROOT'))
    p.add_argument('--pub', required=True)
    p.add_argument('--tasks', help='restrict to the co-adds in this task list (default <proot>/tasks_lgtest.tsv)')
    p.add_argument('--out', default='logg_test.csv')
    a = p.parse_args()

    pub = pd.read_csv(a.pub)
    pub['key'] = pub['star' if 'star' in pub else 'target_id'].map(star)
    tasks = pd.read_csv(a.tasks or os.path.join(a.proot, 'tasks_lgtest.tsv'), sep='\t')
    tasks.columns = [c.lstrip('#') for c in tasks.columns]
    runs = {(r.target.replace(' ', '_').replace('/', '_') + f'__{r.inst}_R{r.R}') for r in tasks.itertuples()}

    rows = []
    for c, d, _ in CONFIGS:
        for wd in glob.glob(os.path.join(a.proot, d, '*')):
            if os.path.basename(wd) in runs:
                r = read_run_paws(wd)
                rows.append(dict(cfg=c, run=r['run'], key=star(r.get('target', '')), mode=r['mode'],
                                 teff=r.get('teff'), logg=r.get('logg'), feh=r.get('feh'), efeh=r.get('efeh'),
                                 vsini=r.get('vsini'), snr=r.get('snr'), niter=r.get('synth_niter'),
                                 ew_skipped=r.get('ew_skipped')))
    df = pd.DataFrame(rows)
    ok = df[df['mode'] == 'synth']
    print('co-adds with a result:', ok.groupby('cfg').size().to_dict(), ' not finished/failed:',
          df[df['mode'] != 'synth'].groupby('cfg').size().to_dict())

    w = ok.pivot_table(index=['run', 'key'], columns='cfg', values=['feh', 'teff', 'logg'], aggfunc='first')
    w.columns = [f'{v}_{c}' for v, c in w.columns]
    w = w.reset_index().merge(pub[['key', 'teff_pub', 'logg_pub', 'feh_pub', 'feh_pub_err']], on='key', how='left')
    for c, _, _ in CONFIGS:
        if f'feh_{c}' in w:
            w[f'dfeh_{c}'] = w[f'feh_{c}'] - w.feh_pub
            w[f'dteff_{c}'] = w[f'teff_{c}'] - w.teff_pub
    w.to_csv(a.out, index=False)

    show = ['run'] + [x for c, _, _ in CONFIGS for x in (f'dfeh_{c}',) if x in w] + \
           [x for c, _, _ in CONFIGS for x in (f'teff_{c}', f'logg_{c}') if x in w] + ['teff_pub', 'feh_pub']
    pd.set_option('display.width', 250)
    print(w[show].round(3).to_string(index=False))

    print('\n[Fe/H] - published PAWS, same co-adds in every configuration listed (raw, no instrument offset)')
    have = [c for c, _, _ in CONFIGS if f'feh_{c}' in w]
    for grp, cfgs in (('A,B (all stars)', [c for c in 'AB' if c in have]),
                      ('A,B,C,D (stars with published Teff)', [c for c in 'ABCD' if c in have]),
                      ('A,E (narrow vs wide window)', [c for c in 'AE' if c in have])):
        sub = w.dropna(subset=[f'feh_{c}' for c in cfgs] + (['teff_pub'] if 'C' in cfgs else []))
        print(f'  -- {grp}: {len(sub)} co-adds')
        for c, d, lab in CONFIGS:
            if c not in cfgs:
                continue
            x = sub[f'dfeh_{c}']
            dt = sub[f'dteff_{c}']
            print(f'  {c} {lab:24s} median {x.median():+.3f}  rms {np.sqrt(np.mean(x**2)):.3f}  robust sigma '
                  f'{rsig(x):.3f}   Teff - pub median {dt.median():+5.0f} K   log g median {sub[f"logg_{c}"].median():.2f}')
    if {'A', 'B'} <= set(have):
        s = w.dropna(subset=['feh_A', 'feh_B'])
        print(f'\n  log g freed (B - A): log g {np.median(s.logg_B - s.logg_A):+.2f}, Teff {np.median(s.teff_B - s.teff_A):+.0f} K, '
              f'[Fe/H] {np.median(s.feh_B - s.feh_A):+.3f} (median over {len(s)} co-adds)')
        x = s.teff_A - s.teff_pub
        y = s.dfeh_A
        k = x.notna() & y.notna()
        if k.sum() > 3:
            sl = np.polyfit(x[k] / 100, y[k], 1)[0]
            print(f'  run A: d[Fe/H] vs dTeff slope {sl:+.3f} dex / 100 K, correlation {np.corrcoef(x[k], y[k])[0, 1]:+.2f}')
    if {'A', 'E'} <= set(have):
        s = w.dropna(subset=['feh_A', 'feh_E'])
        print(f'  wide window (E - A): Teff {np.median(s.teff_E - s.teff_A):+.0f} K, [Fe/H] {np.median(s.feh_E - s.feh_A):+.3f}, '
              f'rms of the change {np.sqrt(np.mean((s.feh_E - s.feh_A)**2)):.3f} (over {len(s)} co-adds)')
    print('->', a.out)


if __name__ == '__main__':
    main()
