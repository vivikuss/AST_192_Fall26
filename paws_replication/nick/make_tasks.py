#!/usr/bin/env python3
"""Build the ZASPE task list (one line per co-add) from Nick's data tree.

Reads only file names under coadd/ and catalogs/targets.csv, without opening
any spectra, so it is light enough to run on the login node.

Output (TSV, with a header line starting with '#'):
    target  sample  inst  R  coadd_path  fixG  efixG  teff_prior  flag

fixG/efixG: log g held fixed in ZASPE. The default source is the TIC log g in
targets.csv. Column names are auto-detected; check what it prints, and use
--logg-col / --elogg-col to override. --logg-file takes a CSV
(target_id, logg, elogg) that wins over the TIC values, e.g. eclipse/transit
density log g once you have it. Use --free-logg to let ZASPE fit log g
(fixG = -1).

flag notes stars that fall outside the Brahm "R" library (Teff 4000-7000 K).
They still get a task line, but expect grid-edge results.
"""
import argparse
import glob
import os
import re
import sys

import numpy as np
import pandas as pd

D_DEFAULT = '/cluster/tufts/martinlab/ndahle01/metallicity'


def pick_col(cols, pattern, exclude=r'err|^e_|_e$|sig|unc|lo$|hi$|min|max'):
    hits = [c for c in cols if re.search(pattern, c, re.I) and not re.search(exclude, c, re.I)]
    return hits[0] if hits else None


def pick_err_col(cols, base):
    if base is None:
        return None
    for c in cols:
        if re.search(r'err|^e_|_e$|sig|unc', c, re.I) and base.lower().replace('_', '') in c.lower().replace('_', ''):
            return c
    return None


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--data', default=os.environ.get('NICK_D', D_DEFAULT))
    p.add_argument('--out', required=True, help='task list to write (TSV)')
    p.add_argument('--logg-col'), p.add_argument('--elogg-col'), p.add_argument('--teff-col')
    p.add_argument('--logg-file', help='CSV target_id,logg,elogg overriding the TIC log g')
    p.add_argument('--elogg-default', type=float, default=0.10,
                   help='efixG when no error is available (default 0.10 dex)')
    p.add_argument('--elogg-floor', type=float, default=0.05, help='minimum efixG (default 0.05)')
    p.add_argument('--free-logg', action='store_true', help='fit log g freely (fixG=-1)')
    p.add_argument('--only', help='file with target_ids to keep (one per line), e.g. a benchmark list')
    p.add_argument('--inst', help='comma list of instruments to keep, e.g. HARPS,FEROS')
    p.add_argument('--coadd-dir', default='coadd',
                   help="co-add folder under --data (default coadd; Nick's CORALIE co-adds are in coadd_ew)")
    p.add_argument('--skip-done', action='append', default=[], metavar='RUNS_DIR',
                   help='leave out co-adds already fitted in this runs directory (a PAWS params_synth_pipeline*.csv '
                        'or ZASPE *zaspe_out* exists); repeatable')
    a = p.parse_args(argv)

    tg = pd.read_csv(os.path.join(a.data, 'catalogs', 'targets.csv'))
    cols = list(tg.columns)
    lcol = a.logg_col or pick_col(cols, r'logg')
    ecol = a.elogg_col or pick_err_col(cols, lcol)
    tcol = a.teff_col or pick_col(cols, r'teff')
    scol = 'sample' if 'sample' in cols else pick_col(cols, r'sample|class|type')
    print(f'targets.csv columns: {cols}')
    print(f'using logg={lcol!r} elogg={ecol!r} teff={tcol!r} sample={scol!r}')
    if lcol is None and not a.free_logg:
        sys.exit('no log g column found: pass --logg-col, or --free-logg')
    tg = tg.set_index('target_id')

    override = {}
    if a.logg_file:
        lf = pd.read_csv(a.logg_file)
        override = {r.target_id: (r.logg, getattr(r, 'elogg', np.nan)) for r in lf.itertuples()}
        print(f'{len(override)} log g overrides from {a.logg_file}')

    keep = None
    if a.only:
        keep = {l.strip() for l in open(a.only) if l.strip() and not l.startswith('#')}
    insts = set(a.inst.split(',')) if a.inst else None

    def done(target, inst, R):
        name = target.replace(' ', '_').replace('/', '_') + f'__{inst}_R{R}'
        return any(glob.glob(os.path.join(r, name, 'params_synth_pipeline*.csv'))
                   or glob.glob(os.path.join(r, name, '*zaspe_out*'))
                   or glob.glob(os.path.join(r, name, 'out', '*zaspe_out*')) for r in a.skip_done)

    rows, nmiss, ndone = [], 0, 0
    for path in sorted(glob.glob(os.path.join(a.data, a.coadd_dir, '*', '*_R*.fits'))):
        target = os.path.basename(os.path.dirname(path))
        if target == 'index' or (keep is not None and target not in keep):
            continue
        m = re.match(r'(.+)_R(\d+)\.fits$', os.path.basename(path))
        if not m:
            continue
        inst, R = m.group(1), int(m.group(2))
        if insts and inst not in insts:
            continue
        if a.skip_done and done(target, inst, R):
            ndone += 1
            continue
        if target not in tg.index:
            nmiss += 1
            continue
        t = tg.loc[target]
        if isinstance(t, pd.DataFrame):
            t = t.iloc[0]
        teff = float(t[tcol]) if tcol and pd.notna(t[tcol]) else np.nan
        fixG, efixG = -1.0, -1.0
        if not a.free_logg:
            if target in override:
                lg, el = override[target]
            else:
                lg = t[lcol]
                el = t[ecol] if ecol else np.nan
            if pd.notna(lg):
                el = el if pd.notna(el) and el > 0 else a.elogg_default
                fixG, efixG = round(float(lg), 3), round(max(float(el), a.elogg_floor), 3)
        flags = []
        if np.isfinite(teff) and not 4000 <= teff <= 7000:
            flags.append('TEFF_OFFGRID')
        if not a.free_logg and fixG < 0:
            flags.append('LOGG_FREE_NOPRIOR')
        if fixG > 0 and not 2.0 <= fixG <= 5.0:
            flags.append('LOGG_OFFGRID')
        rows.append([target, t[scol] if scol else '?', inst, R, path, fixG, efixG,
                     # '-' not '': bash `read` with IFS=tab merges empty fields and shifts columns
                     '-' if not np.isfinite(teff) else int(round(teff)), ','.join(flags) or '-'])

    with open(a.out, 'w') as fh:
        fh.write('#target\tsample\tinst\tR\tcoadd_path\tfixG\tefixG\tteff_prior\tflag\n')
        for r in rows:
            fh.write('\t'.join(str(x) for x in r) + '\n')
    df = pd.DataFrame(rows, columns=['target', 'sample', 'inst', 'R', 'path', 'fixG', 'efixG', 'teff', 'flag'])
    print(f'wrote {len(rows)} tasks to {a.out}  ({nmiss} co-adds had no targets.csv row'
          + (f'; {ndone} already fitted, skipped' if a.skip_done else '') + ')')
    if len(df):
        print(df.groupby(['sample', 'inst']).size().to_string())
        print('flags:', df.flag.value_counts().to_dict())


if __name__ == '__main__':
    main()
