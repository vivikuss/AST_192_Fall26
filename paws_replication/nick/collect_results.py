#!/usr/bin/env python3
"""Gather ZASPE outputs into one CSV and, optionally, compare them with Nick's [Fe/H].

  python collect_results.py --zroot $ZROOT [--runtag X] [--tasks $ZROOT/tasks_bench.tsv] \
      [--nick /cluster/tufts/martinlab/ndahle01/metallicity/results/metallicity_final.csv]

Sources, newest file per run directory:
  PE/E mode: *zaspe_out.fits in the run dir (header TEFF, LOGG, FEH, VSINI, RV and E*).
  P mode:    out/*zaspe_out.txt (line 2 holds Teff, logg, [Fe/H], vsini, RV; no errors).

Outputs:
  zaspe_results[_tag].csv           one row per co-add
  zaspe_results[_tag]_vs_nick.csv   one row per target. ZASPE co-adds are averaged per target
                                    (inverse-variance weighted if errors exist) and merged with
                                    Nick's table.

Nick's metallicity_final.csv has one row per target_id. The columns compared against are:
  feh           Nick's final, zero-point-calibrated [Fe/H]  (the main comparison)
  feh_raw       Nick's [Fe/H] before the zero point (ZASPE has no zero point applied)
  st_met        NASA Exoplanet Archive literature [Fe/H] (hot Jupiter hosts)
  cal_feh       literature value for Nick's calibration stars
  paws_lit_feh  PAWS/EBLM literature [Fe/H]
Columns that are missing are skipped. Add more with --ref-cols.
"""
import argparse
import glob
import json
import os
import re

import numpy as np
import pandas as pd
from astropy.io import fits

REF_COLS = ['feh', 'feh_raw', 'st_met', 'cal_feh', 'paws_lit_feh']


def newest(pattern):
    fs = glob.glob(pattern)
    return max(fs, key=os.path.getmtime) if fs else None


def read_run(wd):
    rec = {'run': os.path.basename(wd)}
    m = re.match(r'(.+)__(.+)_R(\d+)$', rec['run'])
    if m:
        rec.update(target=m.group(1), inst=m.group(2), R=int(m.group(3)))
    pj = newest(os.path.join(wd, '*_prep.json'))
    if pj:
        j = json.load(open(pj))
        rec['n_orders'] = j['n_orders']
        rec['resi'] = j.get('r_out')
    f = newest(os.path.join(wd, '*zaspe_out.fits'))
    if f:
        h = fits.getheader(f)
        for k in ('TEFF', 'LOGG', 'FEH', 'VSINI', 'RV', 'ETEFF', 'ELOGG', 'EFEH', 'EVSINI', 'ERV', 'FIXG'):
            rec[k.lower()] = h.get(k)
        rec['mode'] = 'PE'
        return rec
    t = newest(os.path.join(wd, 'out', '*zaspe_out.txt'))
    if t:
        vals = open(t).read().splitlines()[1].split()
        for k, v in zip(('teff', 'logg', 'feh', 'vsini', 'rv'), vals):
            rec[k] = float(v)
        rec['mode'] = 'P'
        return rec
    rec['mode'] = 'FAILED'
    return rec


def read_run_paws(wd):
    """PAWS run dir from paws_replication/nick/run_paws_one.sh: params_synth_pipeline*.csv + run_log.json."""
    rec = {'run': os.path.basename(wd)}
    m = re.match(r'(.+)__(.+)_R(\d+)$', rec['run'])
    if m:
        rec.update(target=m.group(1), inst=m.group(2), R=int(m.group(3)))
    lp = os.path.join(wd, 'run_log.json')
    if os.path.exists(lp):
        lg = json.load(open(lp))
        rec.update(snr=lg.get('prep', {}).get('snr'), rv=lg.get('prep', {}).get('rv'),
                   n_coadd_bad=lg.get('prep', {}).get('n_coadd_bad'),
                   ew_skipped=lg.get('ew', {}).get('ew_skipped'), n_fe_lines=lg.get('ew', {}).get('n_fe_lines'),
                   fix_logg=lg.get('fix_logg'), fix_teff=lg.get('fix_teff'),
                   minutes=round(sum(v for k, v in lg.items() if k.endswith('_seconds')) / 60, 1))
        for k, v in lg.items():
            if k.startswith('synth') and isinstance(v, dict):
                # runs from before --synth-maxiter existed used the PAWS cap of 6
                rec.update(synth_rms=v.get('rms'), synth_niter=v.get('niter'),
                           synth_maxiter=v.get('max_iter', lg.get('synth_maxiter', 6)))
    p = newest(os.path.join(wd, 'params_synth_pipeline*.csv'))
    if not p:
        rec['mode'] = 'FAILED' if os.path.exists(lp) else 'NOT_RUN'
        return rec
    t = pd.read_csv(p).set_index('Parameter')
    names = {'teff': 'teff', 'logg': 'logg', 'MH': 'feh', 'vsini': 'vsini', 'vmic': 'vmic', 'vmac': 'vmac'}
    for src, dst in names.items():
        if src in t.index:
            rec[dst] = float(t.loc[src, 'Value'])
            rec['e' + dst] = float(t.loc[src, 'Errors'])
    rec['mode'] = 'synth'
    e = os.path.join(wd, 'params.csv')   # EW-stage result, for reference
    if os.path.exists(e):
        te = pd.read_csv(e).set_index('Parameter')
        rec['teff_ew'] = float(te.loc['teff', 'Value']) if 'teff' in te.index else np.nan
        rec['feh_ew'] = float(te.loc['MH', 'Value']) if 'MH' in te.index else np.nan
    return rec


def per_target(g):
    e = g['efeh'].astype(float) if 'efeh' in g else pd.Series(np.nan, index=g.index)
    if e.notna().all() and (e > 0).all():
        w = 1 / e**2
        feh, efeh = np.sum(w * g.feh) / w.sum(), w.sum() ** -0.5
    else:
        feh, efeh = g.feh.mean(), np.nan
    return pd.Series({'feh_zaspe': feh, 'efeh_zaspe': efeh, 'teff_zaspe': g.teff.mean(),
                      'n_coadd': len(g), 'coadds': ';'.join(f'{i}_R{r}' for i, r in zip(g.inst, g.R)),
                      'feh_spread': g.feh.max() - g.feh.min() if len(g) > 1 else np.nan})


def stats(x):
    x = x.dropna()
    if not len(x):
        return 'N=   0'
    return (f'N={len(x):4d}  median={x.median():+.3f}  mean={x.mean():+.3f}  '
            f'robust sigma={1.4826 * np.median(np.abs(x - x.median())):.3f}')


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--zroot', '--root', dest='zroot', default=os.environ.get('ZROOT'),
                   help='pipeline output root (ZASPE: $ZROOT, PAWS: $PROOT)')
    p.add_argument('--pipeline', choices=['zaspe', 'paws'], default='zaspe')
    p.add_argument('--runtag', default='')
    p.add_argument('--tasks', help='task list, used to attach sample/flags (default $ZROOT/tasks.tsv)')
    p.add_argument('--nick')
    p.add_argument('--ref-cols', default=','.join(REF_COLS),
                   help=f'reference [Fe/H] columns in Nick\'s table (default {",".join(REF_COLS)})')
    p.add_argument('--out', help='output CSV (default <root>/<pipeline>_results[_tag].csv)')
    p.add_argument('--keep-flagged', action='store_true', help='include quality-flagged co-adds in the summary')
    p.add_argument('--cool', type=float, default=5300, help='PAWS: flag fitted Teff below this (default 5300)')
    p.add_argument('--max-rms', type=float, default=None,
                   help='PAWS: flag synthesis rms above this (default: off; the full run showed RMS > 0.05 mostly marks cool metal-rich stars, not bad fits)')
    p.add_argument('--min-snr', type=float, default=30, help='PAWS: flag co-adds with S/N below this (default 30)')
    p.add_argument('--hot', type=float, default=6700, help='PAWS: flag fitted Teff above this (default 6700)')
    p.add_argument('--ewskip-ok', action='store_true',
                   help='PAWS: do not flag fits whose EW stage was skipped (fast rotators)')
    a = p.parse_args()
    P = a.pipeline.upper()
    reader = read_run_paws if a.pipeline == 'paws' else read_run

    runs = os.path.join(a.zroot, 'runs' + (f'_{a.runtag}' if a.runtag else ''))
    df = pd.DataFrame([reader(d) for d in sorted(glob.glob(os.path.join(runs, '*'))) if os.path.isdir(d)])
    tasks = a.tasks or os.path.join(a.zroot, 'tasks.tsv')
    if os.path.exists(tasks) and len(df):
        tk = pd.read_csv(tasks, sep='\t', na_values=['-'])
        tk.columns = [c.lstrip('#') for c in tk.columns]
        tk['target'] = tk['target'].astype(str).str.replace(' ', '_').str.replace('/', '_')
        df = df.merge(tk[['target', 'sample', 'inst', 'R', 'fixG', 'efixG', 'teff_prior', 'flag']],
                      on=['target', 'inst', 'R'], how='left')
    out = a.out or os.path.join(a.zroot, f'{a.pipeline}_results{"_" + a.runtag if a.runtag else ""}.csv')
    df.to_csv(out, index=False)
    print(f'{len(df)} runs -> {out}')
    if not len(df):
        return
    print(df['mode'].value_counts().to_string())
    ok = df[~df['mode'].isin(['FAILED', 'NOT_RUN'])].copy()
    if not len(ok):
        return
    if a.pipeline == 'zaspe':
        edge = ok[(ok.teff <= 4000) | (ok.teff >= 7000) | (ok.feh <= -1.0) | (ok.feh >= 0.5)]
        lim = 'Teff 4000/7000 or [Fe/H] -1/+0.5'
    else:  # iSpec ATLAS9 grid and the PAWS cap on initial [M/H]; runaway log g (if free)
        edge = ok[(ok.feh >= 0.49) | (ok.feh <= -2.4) | (ok.logg <= 1.0) | (ok.logg >= 4.99)]
        lim = '[M/H] +0.5/-2.5 or log g 1/5'
    print(f'{len(edge)} fits at a grid edge ({lim}): {", ".join(edge.run) if len(edge) else "-"}')
    if a.pipeline == 'paws' and 'ew_skipped' in ok:
        print(f'EW stage skipped (vsini_est > 10): {int(ok.ew_skipped.map(lambda v: v is True or str(v).lower() in ("true", "1")).sum())} of {len(ok)}; '
              f'median runtime {ok.minutes.median():.0f} min')

    # quality flags: flagged co-adds are kept in the CSVs but left out of the summary offsets
    # unless --keep-flagged
    q = pd.Series('', index=ok.index)
    q[ok.index.isin(edge.index)] += 'EDGE,'
    if a.pipeline == 'paws':
        q[ok.teff < a.cool] += 'COOL,'
        q[ok.teff > a.hot] += 'HOT,'
        if 'snr' in ok:
            q[pd.to_numeric(ok.snr, errors='coerce') < a.min_snr] += 'LOWSNR,'
        if 'ew_skipped' in ok and not a.ewskip_ok:
            q[ok.ew_skipped.map(lambda v: v is True or str(v).lower() in ("true", "1"))] += 'EWSKIP,'
        if 'synth_rms' in ok:
            if a.max_rms is not None:
                q[ok.synth_rms.astype(float) > a.max_rms] += 'RMS,'
        if 'synth_niter' in ok:
            q[ok.synth_niter.astype(float) >= ok.synth_maxiter.astype(float)] += 'ITERCAP,'
    ok['qflag'] = q.str.rstrip(',')
    df = df.merge(ok[['run', 'qflag']], on='run', how='left')
    df.to_csv(out, index=False)
    bad = ok[ok.qflag != '']
    rules = 'EDGE' + (f', COOL (Teff < {a.cool:.0f}), HOT (> {a.hot:.0f}), {"RMS (> %s), " % a.max_rms if a.max_rms is not None else ""}ITERCAP, '
                      f'LOWSNR (< {a.min_snr:.0f}), EWSKIP' if a.pipeline == 'paws' else '')
    print(f'{len(bad)} co-adds flagged [{rules}]:')
    if len(bad) <= 40:
        for r in bad.itertuples():
            print(f'   {r.run:40s} {r.qflag:20s} Teff={r.teff:.0f} [Fe/H]={r.feh:+.2f}')
    else:  # too many to list: counts per flag (a co-add can carry several); details are in the CSV
        print(bad.qflag.str.split(',').explode().value_counts().to_string())
        print(f'   (per co-add reasons in the qflag column of {out})')
    if a.pipeline == 'paws' and 'synth_rms' in ok and a.max_rms is not None:   # does the RMS cut remove a particular kind of star?
        r = ok.qflag.str.contains('RMS')
        for lab, g in (('RMS-flagged', ok[r]), ('not RMS-flagged', ok[~r])):
            if len(g):
                print(f'   {lab:16s} N={len(g):4d}  median [Fe/H]={g.feh.median():+.2f}  median Teff={g.teff.median():.0f}'
                      f'  median S/N={pd.to_numeric(g.get("snr"), errors="coerce").median():.0f}')
    if not a.keep_flagged:
        ok = ok[ok.qflag == '']
        print(f'summary below uses the {len(ok)} unflagged co-adds (--keep-flagged to include all)')

    if not a.nick:
        return
    nk = pd.read_csv(a.nick)
    nk['target'] = nk['target_id'].astype(str).str.replace(' ', '_').str.replace('/', '_')
    refs = [c for c in a.ref_cols.split(',') if c in nk.columns]
    keep = ['target'] + refs + [c for c in ('feh_err', 'zp', 'teff', 'logg', 'instruments', 'cal_source', 'sample')
                                if c in nk.columns]
    nk = nk[keep].rename(columns={'teff': 'teff_nick', 'logg': 'logg_nick', 'feh': 'feh_nick',
                                  'feh_raw': 'feh_raw_nick'})
    refs = [{'feh': 'feh_nick', 'feh_raw': 'feh_raw_nick'}.get(c, c) for c in refs]

    per = ok.groupby('target')[['feh', 'teff', 'inst', 'R'] + (['efeh'] if 'efeh' in ok else [])] \
            .apply(per_target).reset_index()
    if 'sample' in ok and ok['sample'].notna().any():   # from the task list
        per = per.merge(ok.groupby('target')['sample'].first().reset_index(), on='target')
        nk = nk.drop(columns=['sample'], errors='ignore')
    cmp_ = per.merge(nk, on='target', how='left')
    for c in refs:
        cmp_[f'd_{c}'] = cmp_['feh_zaspe'] - cmp_[c]
    if 'teff_nick' in cmp_:
        cmp_['d_teff_nick'] = cmp_['teff_zaspe'] - cmp_['teff_nick']
    if a.pipeline != 'zaspe':   # per_target names its columns *_zaspe; relabel for other pipelines
        cmp_ = cmp_.rename(columns={'feh_zaspe': f'feh_{a.pipeline}', 'efeh_zaspe': f'efeh_{a.pipeline}',
                                    'teff_zaspe': f'teff_{a.pipeline}'})
    cout = out.replace('.csv', '_vs_nick.csv')
    cmp_.to_csv(cout, index=False)

    print(f'\n{len(per)} targets with {P} results, {cmp_["feh_nick"].notna().sum() if "feh_nick" in cmp_ else 0} '
          f'matched in Nick\'s table')
    for c in refs + (['teff_nick'] if 'teff_nick' in cmp_ else []):
        print(f'{P:5s} - {c:13s}  all: {stats(cmp_[f"d_{c}"])}')
        if 'sample' in cmp_:
            for v, g in cmp_.groupby('sample'):
                print(f'{"":24s}{v:>4s}: {stats(g[f"d_{c}"])}')
    multi = cmp_[cmp_.n_coadd > 1]
    if len(multi):
        print(f'\nper-star spread between instruments ({P} only), N={len(multi)}: '
              f'median {multi.feh_spread.median():.3f} dex')

    # the science comparison: HJ hosts vs EBLM primaries, this pipeline and (same stars) Nick
    fcol = f'feh_{a.pipeline}'
    if 'sample' in cmp_ and set(cmp_['sample'].dropna()) >= {'HJ', 'EBLM'}:
        print(f'\nHJ vs EBLM, one value per star ({"all co-adds" if a.keep_flagged else "unflagged co-adds only"}):')
        cols = [(fcol, P)] + ([('feh_nick', 'Nick')] if 'feh_nick' in cmp_ else [])
        for col, lab in cols:
            g = {s: cmp_.loc[(cmp_['sample'] == s) & cmp_[col].notna(), col] for s in ('HJ', 'EBLM')}
            dm = g['HJ'].mean() - g['EBLM'].mean()
            se = np.sqrt(g['HJ'].var() / len(g['HJ']) + g['EBLM'].var() / len(g['EBLM']))
            line = (f'   {lab:5s} HJ N={len(g["HJ"]):3d} median={g["HJ"].median():+.3f} | '
                    f'EBLM N={len(g["EBLM"]):3d} median={g["EBLM"].median():+.3f} | '
                    f'HJ-EBLM mean diff={dm:+.3f} +/- {se:.3f}')
            try:
                from scipy.stats import ks_2samp, mannwhitneyu
                line += (f'  KS p={ks_2samp(g["HJ"], g["EBLM"]).pvalue:.2g}'
                         f'  MWU p={mannwhitneyu(g["HJ"], g["EBLM"]).pvalue:.2g}')
            except ImportError:
                pass
            print(line)
    print(f'-> {cout}')


if __name__ == '__main__':
    main()
