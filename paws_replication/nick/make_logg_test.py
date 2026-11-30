#!/usr/bin/env python3
"""Task lists for the log g test: is our offset from published PAWS caused by fixing log g, or by Teff?

Selects the co-adds of stars that have a published PAWS value (--pub, e.g.
paws_replication/reference/published_paws_sophie_he.csv) from existing task lists (make_tasks.py output),
for one instrument (default SOPHIE_HE). It writes two task lists:

  <prefix>.tsv          as in the full run (teff_prior = TIC Teff)  -> run B (log g free)
  <prefix>_pubteff.tsv  teff_prior = published Teff; only stars that have one
                                                               -> runs C (Teff fixed) and D (Teff fixed, log g free)

Run A is the existing full run (log g fixed to TIC, Teff free); nothing new is needed for it.

    python make_logg_test.py --tasks $PROOT/tasks.tsv --tasks $PROOT/tasks_coralie.tsv \
        --pub paws_replication/reference/published_paws_sophie_he.csv --prefix $PROOT/tasks_lgtest
"""
import argparse
import os
import re

import pandas as pd

COLS = ['target', 'sample', 'inst', 'R', 'coadd_path', 'fixG', 'efixG', 'teff_prior', 'flag']


def star(s):
    return re.sub(r'^EBLM[ _]?', '', str(s).strip()).replace(' ', '').replace('_', '')


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--tasks', action='append', required=True, help='task list(s) to select from (repeatable)')
    p.add_argument('--pub', required=True, help='CSV with star (or target_id), teff_pub, feh_pub')
    p.add_argument('--inst', default='SOPHIE_HE', help="comma list of instruments, or 'all' (default SOPHIE_HE)")
    p.add_argument('--prefix', required=True, help='output prefix, e.g. $PROOT/tasks_lgtest')
    a = p.parse_args()

    pub = pd.read_csv(a.pub)
    pub['key'] = pub['star' if 'star' in pub else 'target_id'].map(star)
    pteff = dict(zip(pub.key, pub.teff_pub))

    t = pd.concat([pd.read_csv(f, sep='\t', comment=None, names=COLS, skiprows=1, dtype=str) for f in a.tasks])
    t = t[~t.target.str.startswith('#')].drop_duplicates(['target', 'inst', 'R'])
    t['key'] = t.target.map(star)
    sel = t[t.key.isin(pub.key)]
    if a.inst != 'all':
        sel = sel[sel.inst.isin(a.inst.split(','))]

    missing = sorted(set(pub.key) - set(sel.key))
    sel[COLS].to_csv(a.prefix + '.tsv', sep='\t', index=False, header=['#' + COLS[0]] + COLS[1:])
    pt = sel[sel.key.map(lambda k: pd.notna(pteff.get(k)))].copy()
    pt['teff_prior'] = pt.key.map(lambda k: str(int(round(pteff[k]))))
    pt[COLS].to_csv(a.prefix + '_pubteff.tsv', sep='\t', index=False, header=['#' + COLS[0]] + COLS[1:])

    print(f'{len(sel)} co-adds of {sel.key.nunique()} stars -> {a.prefix}.tsv')
    print(f'{len(pt)} co-adds of {pt.key.nunique()} stars with a published Teff -> {a.prefix}_pubteff.tsv')
    if missing:
        print(f'no {a.inst} co-add in the task lists for: {", ".join(missing)}')
    print(sel[['target', 'inst', 'R', 'fixG', 'teff_prior']].assign(teff_pub=sel.key.map(pteff)).to_string(index=False))


if __name__ == '__main__':
    main()
