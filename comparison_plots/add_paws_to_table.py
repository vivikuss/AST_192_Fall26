"""Add PAWS columns to Nick's feh_comparison_table.csv and report how precise each pipeline's [Fe/H] is.

    python add_paws_to_table.py --table feh_comparison_table.csv \
        --paws $PROOT/paws_results_full.csv [--paws-fixteff $PROOT/paws_results_full_fixteff.csv] \
        --out $PROOT/feh_comparison_table_paws.csv

--paws is the per-co-add CSV from paws_replication/nick/collect_results.py (run it first so `qflag` is current).

PAWS error model
  iSpec's formal [M/H] error (efeh) only reflects photon noise around the best fit and is usually too small.
  A systematic floor f is estimated from stars observed with two or more instruments: pairwise differences
  d = feh_i - feh_j should satisfy d^2 / (efeh_i^2 + efeh_j^2 + 2 f^2) ~ chi^2(1). f is chosen so the median
  of that ratio equals the chi^2(1) median (0.455). Adopted per-co-add error = sqrt(efeh^2 + f^2); a star's
  value is the inverse-variance mean of its kept co-adds.

Added columns (all prefixed paws_):
  feh (instrument offsets corrected, see --inst-offsets), feh_nooffset, feh_err (random: formal + floor + offset error), feh_err_total (random + star-to-star systematic from SWEET-Cat), feh_err_formal, teff, teff_err, logg, vsini, n_coadd, instruments,
  inst_spread, ew_skipped, snr_max, flags, status (ok / excluded:<flags> / not_run),
  minus_table (PAWS - Nick feh), minus_lit, lit_nsigma, lit_check, and fixteff_feh if --paws-fixteff.
"""
import argparse

import numpy as np
import pandas as pd

CHI2_1_MEDIAN = 0.4549


def key(s):
    return s.astype(str).str.strip().str.replace(' ', '_').str.replace('/', '_')


def rsig(x):
    x = pd.Series(x).dropna()
    return 1.4826 * np.median(np.abs(x - x.median())) if len(x) else np.nan


def load(path, drop):
    d = pd.read_csv(path)
    d = d[(d['mode'] == 'synth') & d.feh.notna()].copy()
    d['key'] = key(d['target'])
    d['qflag'] = d.get('qflag', pd.Series('', index=d.index)).fillna('').astype(str)
    d['bad'] = d.qflag.apply(lambda q: any(f in q.split(',') for f in drop))
    d['efeh'] = pd.to_numeric(d.get('efeh'), errors='coerce')
    d['ew_skip'] = d.get('ew_skipped', pd.Series(False, index=d.index)).map(
        lambda v: v is True or str(v).lower() in ('true', '1'))
    d['eoff'] = 0.0          # error of any instrument-offset correction applied to this co-add
    return d


def inst_offsets(d, refs, spec):
    """Per-instrument [Fe/H] offset (how much it reads HIGH) against the reference instruments on the same stars.

    For every star with kept co-adds from a reference instrument and from instrument X, take
    X - mean(reference); the offset is the median over stars, its error 1.253 * robust sigma / sqrt(N).
    spec: 'auto' applies offsets with N >= 10 and |offset| > 3 sigma; 'none' applies nothing; or explicit
    'SOPHIE_HE=-0.05,CORALIE=0.02' (reading-high values; error taken from the data when available).
    Returns {inst: (offset, error, N, applied)}.
    """
    k = d[~d.bad]
    diffs = {}
    for _, g in k.groupby('key'):
        ref = g[g.inst.isin(refs)]
        if not len(ref):
            continue
        for r in g[~g.inst.isin(refs)].itertuples():
            diffs.setdefault(r.inst, []).append(r.feh - ref.feh.mean())
    res = {}
    for inst, x in diffs.items():
        x = np.array(x)
        err = 1.253 * rsig(x) / np.sqrt(len(x)) if len(x) > 2 else np.nan
        res[inst] = [float(np.median(x)), err, len(x), False]
    if spec == 'auto':
        for v in res.values():
            v[3] = bool(v[2] >= 10 and np.isfinite(v[1]) and abs(v[0]) > 3 * v[1])
    elif spec != 'none':
        for item in spec.split(','):
            inst, val = item.split('=')
            old = res.get(inst, [np.nan, np.nan, 0, False])
            res[inst] = [float(val), old[1] if np.isfinite(old[1]) else 0.03, old[2], True]
    return {i: tuple(v) for i, v in res.items()}


def apply_offsets(d, offs):
    d = d.copy()
    for inst, (off, err, n, applied) in offs.items():
        if applied:
            m = d.inst == inst
            d.loc[m, 'feh'] -= off
            d.loc[m, 'eoff'] = err
    return d


def error_floor(d):
    """Systematic floor from instrument-to-instrument repeatability (kept co-adds with formal errors)."""
    k = d[~d.bad & d.efeh.gt(0)]
    pairs = []
    for _, g in k.groupby('key'):
        g = g.reset_index(drop=True)
        for i in range(len(g)):
            for j in range(i + 1, len(g)):
                pairs.append((g.feh[i] - g.feh[j], g.efeh[i] ** 2 + g.efeh[j] ** 2))
    if len(pairs) < 5:
        return 0.0, len(pairs), np.nan
    dd, ss = np.array(pairs).T
    ratio = lambda f: np.median(dd ** 2 / (ss + 2 * f ** 2))
    if ratio(0.0) <= CHI2_1_MEDIAN:
        return 0.0, len(pairs), ratio(0.0)
    lo, hi = 0.0, 1.0
    for _ in range(60):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if ratio(mid) > CHI2_1_MEDIAN else (lo, mid)
    return (lo + hi) / 2, len(pairs), ratio(0.0)


def per_star(d, floor):
    rows = {}
    for k, g in d.groupby('key'):
        keep = g[~g.bad]
        use = keep if len(keep) else g
        ef = use.efeh.where(use.efeh > 0)
        ea = np.sqrt(ef ** 2 + floor ** 2 + use.eoff ** 2)
        if ea.notna().all():
            w = 1 / ea ** 2
            feh, err, err_f = (w * use.feh).sum() / w.sum(), w.sum() ** -0.5, (1 / (1 / ef ** 2).sum()) ** 0.5
        else:
            feh, err, err_f = use.feh.mean(), np.nan, np.nan
        inst = '; '.join(
            f'{r.inst}_R{int(r.R)}={r.feh:+.2f}+-{np.sqrt(r.efeh ** 2 + floor ** 2 + r.eoff ** 2):.2f}' + (f'(excl:{r.qflag})' if r.bad else '')
            for r in g.sort_values('efeh').itertuples())
        flags = sorted(set(','.join(g.qflag).split(',')) - {''})
        rows[k] = dict(
            paws_feh=round(feh, 3), paws_feh_err=round(err, 3), paws_feh_err_formal=round(err_f, 3),
            paws_teff=round(use.teff.mean()), paws_teff_err=round(pd.to_numeric(use.get('eteff'), errors='coerce').mean(), 0),
            paws_logg=round(use.logg.mean(), 2) if 'logg' in use else np.nan,
            paws_vsini=round(use.vsini.mean(), 1) if 'vsini' in use else np.nan,
            paws_n_coadd=len(use), paws_instruments=inst,
            paws_inst_spread=round(use.feh.max() - use.feh.min(), 3) if len(use) > 1 else 0.0,
            paws_ew_skipped=bool(use.ew_skip.any()),
            paws_snr_max=round(pd.to_numeric(g.get('snr'), errors='coerce').max()),
            paws_flags=','.join(flags),
            paws_status='ok' if len(keep) else 'excluded:' + ','.join(sorted(set(','.join(g.qflag).split(',')) - {''})))
    return pd.DataFrame.from_dict(rows, orient='index')


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--table', required=True)
    p.add_argument('--paws', required=True)
    p.add_argument('--paws-fixteff')
    p.add_argument('--drop', default='EDGE,HOT,COOL', help='flags that exclude a co-add (default EDGE,HOT,COOL)')
    p.add_argument('--out', required=True)
    p.add_argument('--inst-offsets', default='auto',
                   help="'auto' (measure every instrument against --ref-insts on shared stars and correct the "
                        "significant ones), 'none', or explicit e.g. 'SOPHIE_HE=-0.05' (how much it reads high)")
    p.add_argument('--ref-insts', default='HARPS,ESPRESSO,FEROS',
                   help='instruments that define the [Fe/H] scale (default HARPS,ESPRESSO,FEROS: they match SWEET-Cat)')
    p.add_argument('--sys', default='auto',
                   help="star-to-star systematic [Fe/H] error for paws_feh_err_total (dex), or 'auto' (from SWEET-Cat)")
    a = p.parse_args()
    drop = [f for f in a.drop.split(',') if f]

    t = pd.read_csv(a.table)
    t['key'] = key(t['target_id'])
    d_raw = load(a.paws, drop)
    refs = a.ref_insts.split(',')
    offs = inst_offsets(d_raw, refs, a.inst_offsets)
    d = apply_offsets(d_raw, offs)
    floor, npair, r0 = error_floor(d)
    ps = per_star(d, floor)
    ps['paws_feh_nooffset'] = per_star(d_raw, floor).paws_feh
    out = t.merge(ps, left_on='key', right_index=True, how='left')
    out['paws_status'] = out.paws_status.fillna('not_run')
    if a.paws_fixteff:
        df = apply_offsets(load(a.paws_fixteff, drop), offs)
        out = out.merge(per_star(df, floor)[['paws_feh']].rename(columns={'paws_feh': 'paws_fixteff_feh'}),
                        left_on='key', right_index=True, how='left')

    out['paws_minus_table'] = (out.paws_feh - out.feh).round(3)
    out['paws_minus_lit'] = (out.paws_feh - out.lit_feh).round(3)
    # star-to-star systematic error (Teff, line list...): invisible between instruments, so estimate it from the
    # scatter against SWEET-Cat (homogeneous, small errors) after removing SWEET-Cat's and PAWS's random errors
    if a.sys == 'auto':
        sw = out[(out.paws_status == 'ok') & out.lit_source.fillna('').str.startswith('SWEET') & out.lit_feh.notna()]
        s = rsig(sw.paws_feh - sw.lit_feh)
        sys_err = np.sqrt(max(s ** 2 - sw.lit_feh_err.median() ** 2 - sw.paws_feh_err.median() ** 2, 0)) \
            if len(sw) >= 20 else 0.06
        sys_note = f'from {len(sw)} SWEET-Cat stars (robust sigma {s:.3f})' if len(sw) >= 20 else 'default'
    else:
        sys_err, sys_note = float(a.sys), 'given'
    out['paws_feh_err_total'] = np.sqrt(out.paws_feh_err ** 2 + sys_err ** 2).round(3)
    sig = np.sqrt(out.paws_feh_err_total ** 2 + out.lit_feh_err.fillna(0.1) ** 2)
    out['paws_lit_nsigma'] = (out.paws_minus_lit.abs() / sig).round(1)
    out['paws_lit_check'] = np.select([out.paws_lit_nsigma.isna(), out.paws_lit_nsigma <= 2.0,
                                       out.paws_lit_nsigma <= 3.0], ['', 'agrees', 'marginal'], 'disagrees')
    out.drop(columns='key').to_csv(a.out, index=False)

    # ---------------------------------------------------------------- precision report
    L = []
    pr = L.append
    ok = out[out.paws_status == 'ok']
    pr(f'{len(t)} stars in the table; PAWS: {(out.paws_status == "ok").sum()} ok, '
       f'{out.paws_status.str.startswith("excluded").sum()} excluded ({"/".join(drop)}), '
       f'{(out.paws_status == "not_run").sum()} not run')
    pr(f'\n0) Instrument offsets vs {"+".join(refs)} on shared stars (reads high by; corrected = feh - offset)')
    for inst, (off, err, n, applied) in sorted(offs.items()):
        pr(f'   {inst:10s} N={n:3d}  offset {off:+.3f} +- {err:.3f}  ' + ('APPLIED' if applied else 'not applied'))
    pr('   (paws_feh and paws_instruments are corrected; paws_feh_nooffset is not)')
    pr('\n1) Formal (fit) errors, per co-add')
    k = d[~d.bad]
    pr(f'   PAWS iSpec formal error: median {k.efeh.median():.3f} dex (16-84%: {k.efeh.quantile(.16):.3f}-{k.efeh.quantile(.84):.3f})')
    for inst, g in k.groupby('inst'):
        pr(f'      {inst:10s} N={len(g):3d}  median {g.efeh.median():.3f}')
    if 'feh_err' in t:
        pr(f'   Nick feh_err (per star):  median {t.feh_err.median():.3f} dex')
        if 'reliability' in t:
            for r, g in t.groupby('reliability'):
                pr(f'      grade {r}  N={len(g):3d}  median {g.feh_err.median():.3f}')
    pr('\n2) Repeatability between instruments (same star, different co-adds; PAWS kept co-adds)')
    pr(f'   {npair} pairs; median d^2/(formal^2 sum) = {r0:.2f} (1 would mean formal errors are right; '
       f'chi2(1) median is 0.455)')
    pr(f'   -> systematic floor f = {floor:.3f} dex added in quadrature; adopted per-star error: median '
       f'{ok.paws_feh_err.median():.3f} (16-84%: {ok.paws_feh_err.quantile(.16):.3f}-{ok.paws_feh_err.quantile(.84):.3f})')
    m = ok[ok.paws_n_coadd > 1]
    pr(f'   median max-min spread for {len(m)} multi-instrument stars: PAWS {m.paws_inst_spread.median():.3f}'
       + (f', Nick {t.loc[t.n_instruments_fit > 1, "inst_spread"].median():.3f}' if 'inst_spread' in t else ''))
    pr(f'   systematic (star-to-star) error {sys_err:.3f} dex ({sys_note}); total error paws_feh_err_total: '
       f'median {ok.paws_feh_err_total.median():.3f}  <- quote this one; the agrees/disagrees check uses it')
    pr('\n3) Accuracy against literature (same stars, PAWS ok); robust sigma, and with the literature error removed')
    for src, g in ok[ok.lit_feh.notna()].groupby(ok.lit_source.fillna('').str.split(':').str[0]):
        if len(g) < 5:
            continue
        le = g.lit_feh_err.median()
        for lab, col in (('PAWS', 'paws_feh'), ('Nick', 'feh')):
            dx = g[col] - g.lit_feh
            s = rsig(dx)
            pr(f'   {src:13s} {lab}: N={len(g):3d} median {dx.median():+.3f}  sigma {s:.3f}  '
               f'(intrinsic ~{np.sqrt(max(s ** 2 - le ** 2, 0)):.3f}; lit err {le:.3f})')
    sw = ok[ok.lit_source.fillna('').str.startswith('SWEET')]
    if len(sw):
        pr('   PAWS - SWEET-Cat by best (first-listed) instrument, after offsets:')
        for inst, g in sw.groupby(sw.paws_instruments.str.split('_R').str[0]):
            pr(f'      {inst:10s} N={len(g):3d}  median {(g.paws_feh - g.lit_feh).median():+.3f}')
    pr('\n4) PAWS - Nick (same stars)')
    for lab, g in [('all', ok)] + ([(f'grade {r}', g) for r, g in ok.groupby('reliability')] if 'reliability' in ok else []) \
            + [(s, g) for s, g in ok.groupby('sample')]:
        pr(f'   {lab:8s} N={len(g):3d}  median {g.paws_minus_table.median():+.3f}  sigma {rsig(g.paws_minus_table):.3f}')
    fast = ok.vbroad >= 10 if 'vbroad' in ok else ok.paws_ew_skipped
    for lab, g in (('vbroad<10', ok[~fast]), ('vbroad>=10', ok[fast])):
        pr(f'   {lab:10s} N={len(g):3d}  PAWS-Nick median {g.paws_minus_table.median():+.3f}  '
           f'PAWS-lit {(g.paws_feh - g.lit_feh).median():+.3f}  Nick-lit {(g.feh - g.lit_feh).median():+.3f}')
    pr('\n5) Literature check counts (PAWS ok stars with a literature value)')
    c = ok[ok.paws_lit_check != '']
    pr('   PAWS: ' + ', '.join(f'{k} {v}' for k, v in c.paws_lit_check.value_counts().items()))
    if 'lit_check' in c:
        pr('   Nick: ' + ', '.join(f'{k} {v}' for k, v in c.lit_check.value_counts().items()))
    rep = '\n'.join(L)
    print(rep)
    open(a.out.rsplit('.', 1)[0] + '_precision.txt', 'w').write(rep + '\n')
    print(f'\n-> {a.out}\n-> {a.out.rsplit(".", 1)[0]}_precision.txt')


if __name__ == '__main__':
    main()
