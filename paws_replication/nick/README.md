# PAWS on Nick's co-adds (Tufts Pax)

This runs the PAWS reimplementation (`../paws_headless.py`: iSpec EW stage, then synthesis) on the same
co-adds and task lists as the ZASPE cross-check (not included in this repository), so ZASPE, PAWS and Nick can be compared star by star.
Nick's tree stays read-only. Outputs go to `$PROOT = /cluster/tufts/martinlab/$USER/paws_nick`.

## What differs from the BEBOP/EBLM PAWS runs

All of these are opt-in flags of `paws_headless.py`, set by `run_paws_one.sh`:

| flag | why |
|---|---|
| `--wmin 500 --wmax 630` | the co-adds span 500-630 nm (the PAWS default is 420-680) |
| `--clean-coadd` | removes flux = 0 gaps, filler runs and smooth gap fills such as the UVES CCD gap, using the same rules as the ZASPE adapter. Without it they would wreck the spline continuum. |
| `--fix-logg <TIC log g>` | holds log g fixed in both the EW stage (free: Teff, vmic) and synthesis (free: Teff, [M/H], vsini), matching Nick and ZASPE. `FIXLOGG=0` frees it again. |
| `--init-teff <TIC Teff>` | better starting point, which matters most for fast rotators, where the EW stage is skipped and the fit used to start from the G2 default |

The co-adds are already in air wavelengths, in the rest frame and normalised. PAWS still measures the
RV (expect about 0) and refits the continuum, which is harmless.

## Steps (from /cluster/tufts/martinlab/nhorn02/ast192)

```bash
export PROOT=/cluster/tufts/martinlab/$USER/paws_nick
export D=/cluster/tufts/martinlab/ndahle01/metallicity; export P3=~/miniforge3/envs/paws/bin/python
mkdir -p $PROOT paws_replication/nick/logs
$P3 paws_replication/nick/make_tasks.py --out $PROOT/tasks.tsv   # one line per co-add; --only <list> for a benchmark subset
cp $PROOT/tasks.tsv $PROOT/tasks_bench.tsv                         # or a subset of it

N=$(grep -vc '^#' $PROOT/tasks_bench.tsv)
TASKS=$PROOT/tasks_bench.tsv sbatch --array=1-$N paws_replication/nick/paws_nick_array.sbatch

# when squeue is empty:
$P3 paws_replication/nick/collect_results.py --pipeline paws --root $PROOT --tasks $PROOT/tasks_bench.tsv \
    --nick $D/results/metallicity_final.csv
```

Each run directory `$PROOT/runs/<target>__<INST>_R<res>/` holds:
- `prepared_1_.fits`, the cleaned and normalised spectrum
- `params.csv` (EW stage) and `params_synth_pipeline.csv` (final values)
- `run_log.json` (S/N, RV, pixels removed, whether the EW stage was skipped, timings)
- `stdout.log`

Variants: `RUNTAG=freelogg FIXLOGG=0 ...`, `RUNTAG=fixteff FIXTEFF=1 ...` (Teff held at the task
list's TIC Teff, to isolate how much of a [Fe/H] difference is Teff), or `RUNTAG=fixmh EXTRA=--fix-mh ...`.
Then pass `--runtag <tag>` to `collect_results.py`. Finished runs are skipped on resubmit unless `FORCE=1`.

The synthesis iteration cap is `SYNTH_MAXITER=15` (upstream PAWS uses 6). In the first benchmark, 7 of
27 fits stopped at 6.

`collect_results.py --pipeline paws` flags co-adds and leaves them out of the summary offsets
(`--keep-flagged` puts them back):
- `COOL`: fitted Teff < 5300 K (`--cool`). PAWS overestimated Teff and [Fe/H] for WASP-43 and HD 189733.
- `RMS`: synthesis rms > 0.05 (`--max-rms`).
- `ITERCAP`: the synthesis hit the iteration cap.
- `EDGE`: at a grid edge.

Flagged co-adds stay in the CSVs, with their reason in the `qflag` column.

Runtime: 2-6 h per co-add on one core in earlier PAWS runs (the limit is 10 h). Check the median in the
`collect_results.py` output after the benchmark before scaling to the full `tasks.tsv`.
