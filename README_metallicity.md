# Hot Jupiter hosts vs EBLM primaries: metallicity with PAWS

This project measures homogeneous stellar metallicities ([Fe/H]) for two samples of F/G/K stars and compares them:

- **HJ**: hot Jupiter host stars (316 stars).
- **EBLM**: primaries of eclipsing binaries with low-mass M-dwarf companions (301 stars).

The question is whether hot Jupiter hosts are more metal-rich than otherwise similar stars that have a close
stellar companion instead of a planet.

[Fe/H] is measured with a headless re-implementation of the **PAWS** pipeline (Freckelton et al. 2024, MNRAS 531,
4085; iSpec equivalent widths followed by spectral synthesis). It runs on the co-added archival spectra of
Nick Dahlen's metallicity project (HARPS, ESPRESSO, FEROS, UVES, SOPHIE HE/HR, CORALIE) on the Tufts **Pax**
cluster. Results are cross-checked against Nick's ARES+MOOG pipeline and against the literature
(SWEET-Cat, the NASA Exoplanet Archive, and published EBLM/BEBOP PAWS values).

## Main result

| Comparison (PAWS, instrument offsets applied) | HJ − EBLM median [Fe/H] |
|---|---|
| Full sample (263 HJ, 253 EBLM) | **+0.15 ± 0.02 dex** |
| Matched in Teff and line broadening | +0.14 to +0.17 |
| WASP-discovered hot Jupiter hosts only | +0.14 to +0.17 |
| Slow rotators only (vbroad < 10 km/s) | +0.18 ± 0.03 |

Errors are bootstrap 1σ. Hot Jupiter hosts are more metal-rich by about 7σ under every sample cut and analysis
choice tested.

Per-star PAWS precision: ±0.057 dex total (random ~0.034, systematic ~0.046). The systematic part is calibrated
against 207 SWEET-Cat stars.

See `comparison_plots/teff_feh_table.png` (the headline figure) and `comparison_plots/hj_eblm_matched.png` (the
matched comparison).

## Repository layout

```
paws_replication/
  paws_headless.py          PAWS without the Jupyter GUI: prep -> EW stage -> synthesis (iSpec)
  paws_masks/               line masks shipped with upstream PAWS (github.com/alixviolet/PAWS)
  nick/                     run PAWS on Nick's co-adds on Pax (see nick/README.md)
    run_paws_one.sh           one co-add = one task-list line; options are set by environment variables
    paws_nick_array.sbatch    Slurm array wrapper around run_paws_one.sh
    make_logg_test.py         task lists for the log g / Teff / wavelength-window test
    compare_logg_test.py      compares that test's configurations with published PAWS
    make_tasks.py             builds the task list (one line per co-add) from Nick's data tree
    collect_results.py        gathers the run folders into one CSV and adds quality flags
  cluster/                  one-time PAWS/iSpec install on Pax (setup_cluster.sh, README_cluster.md)
  wsl/                      the same setup for Windows Subsystem for Linux (local tests)
  reference/                published PAWS Teff/log g/[Fe/H] (Freckelton+2024, Davis+2026 EBLM XIX)
  compare_benchmarks.py, plot_*.py, figures/   early benchmark diagnostics
comparison_plots/           analysis and figures (run locally on the downloaded tables)
  add_paws_to_table.py        merges PAWS into Nick's table, applies instrument offsets, builds the error budget
  plot_teff_feh.py            Teff vs [Fe/H], HJ vs EBLM (headline figure)
  plot_matched.py             HJ vs EBLM at matched Teff and vbroad, including the WASP-only comparison
  plot_freckelton.py          our PAWS vs published PAWS (Freckelton+2024, Davis+2026)
  feh_comparison_table_paws.csv           final per-star table (Nick's columns + paws_*)
  feh_comparison_table_paws_precision.txt precision and accuracy report
feh_comparison_table.csv    Nick's ARES+MOOG table, an input to add_paws_to_table.py
```

## Running it

### 0. One-time setup on Pax

Pax needs the Tufts VPN when you are off campus.

```bash
ssh <utln>@login.pax.tufts.edu
git clone https://github.com/vivikuss/AST_192_Fall26.git ast192 && cd ast192
module load gcc            # if gcc is missing
bash paws_replication/cluster/setup_cluster.sh   # Miniforge + "paws" env + iSpec in $HOME (~1 GB)
```

### 1. Start every Pax session with

```bash
cd /cluster/tufts/martinlab/<utln>/ast192
export P3=~/miniforge3/envs/paws/bin/python                 # Python of the paws env
export D=/cluster/tufts/martinlab/ndahle01/metallicity      # Nick's data: READ-ONLY, never write here
export PROOT=/cluster/tufts/martinlab/<utln>/paws_nick      # all PAWS outputs go here
```

If `$P3` is empty, `$P3 script.py` fails with "Permission denied". Add the exports to `~/.bashrc` to avoid that.

### 2. Build the task list (login node, light)

```bash
$P3 paws_replication/nick/make_tasks.py --out $PROOT/tasks.tsv                              # coadd/: 500-630 nm
$P3 paws_replication/nick/make_tasks.py --coadd-dir coadd_ew --inst CORALIE --out $PROOT/tasks_coralie.tsv
```

Each line is one co-add: target, sample, instrument, R, path, TIC log g (fixed), TIC Teff (start value), flags.
Use `--skip-done $PROOT/runs_full` to leave out co-adds that are already fitted.

### 3. Fit every co-add (Slurm job array)

```bash
N=$(grep -vc '^#' $PROOT/tasks.tsv)
TASKS=$PROOT/tasks.tsv RUNTAG=full sbatch --time=02:00:00 --array=1-$N%60 paws_replication/nick/paws_nick_array.sbatch
squeue -u $USER            # empty = finished
```

Options (environment variables read by `run_paws_one.sh`):

| Variable | Default | Meaning |
|---|---|---|
| `FIXLOGG` | `1` | `1` holds log g at the TIC value; `0` fits it freely (as upstream PAWS does) |
| `FIXTEFF` | `0` | `1` holds Teff at the task list's Teff |
| `INITTEFF` | `1` | start the fit from the TIC Teff |
| `WMIN`, `WMAX` | `500`, `630` | fit window in nm |
| `SYNTH_MAXITER` | `15` | synthesis iteration cap |
| `RUNTAG` | | outputs go to `$PROOT/runs_<RUNTAG>/<target>__<inst>_R<R>/` |
| `FORCE` | `0` | `1` reruns co-adds that are already done |

Expect about 5–10 minutes per co-add.

### 4. Collect results and build the per-star table

```bash
$P3 paws_replication/nick/collect_results.py --pipeline paws --root $PROOT --runtag full --out $PROOT/paws_results_full.csv
$P3 comparison_plots/add_paws_to_table.py --table feh_comparison_table.csv \
    --paws $PROOT/paws_results_full.csv --paws-fixteff $PROOT/paws_results_full_fixteff.csv \
    --inst-offsets SOPHIE_HE=-0.07,SOPHIE_HR=-0.027,CORALIE=0.071 \
    --out $PROOT/feh_comparison_table_paws.csv
```

`collect_results.py` writes one row per co-add. `add_paws_to_table.py` turns these into one row per star:

- drops co-adds flagged EDGE, HOT (Teff > 6700 K) or COOL (Teff < 5300 K);
- applies the instrument zero points;
- averages each star's co-adds;
- builds the error budget (`paws_feh_err_total` is the error to quote);
- writes the `_precision.txt` report.

### 5. Figures (locally, after copying the table down with `scp`)

```bash
python comparison_plots/plot_teff_feh.py --table comparison_plots/feh_comparison_table_paws.csv --out teff_feh_table.png
python comparison_plots/plot_matched.py  --table comparison_plots/feh_comparison_table_paws.csv --out hj_eblm_matched.png
python comparison_plots/plot_freckelton.py --table comparison_plots/feh_comparison_table_paws.csv --ref Davis
```

On Windows, use the Anaconda Python if plain `python` is not on your PATH (`& "$env:USERPROFILE\anaconda3\python.exe" ...`).

## Analysis choices and caveats

- **log g is fixed to the TIC value.** We tested freeing it on 25 SOPHIE HE co-adds: [Fe/H] moved by only +0.02
  dex, and free log g drifted to unphysical values (2.9–4.7) on low-resolution, fast-rotating spectra.
- **Fit window 500–630 nm**, set by Nick's standard co-adds; published PAWS uses 420–680 nm. Refitting with
  445–680 nm (the `coadd_ew/` co-adds) moved [Fe/H] by +0.03 dex.
- **Instrument offsets** are measured against HARPS, ESPRESSO and FEROS on shared stars. SOPHIE HE reads 0.070
  low, SOPHIE HR 0.027 low and CORALIE 0.071 high; the table corrects all three. `paws_feh_nooffset` keeps the
  raw values.
- **Excluded stars.** Fits with Teff < 5300 K run about 150 K hot, so [Fe/H] comes out about 0.2 dex high (the
  Teff–[Fe/H] degeneracy). Fits above 6700 K sit near the grid edge. Both are excluded from the headline numbers
  but kept in the table, marked `paws_status = excluded:<flags>`.
- **Fast rotators.** PAWS is unbiased for broad lines (PAWS − literature +0.02 dex at vbroad ≥ 10 km/s). Nick's
  ARES+MOOG reads about 0.14 dex low there, which is why his HJ − EBLM difference is larger (+0.23).
- **Published PAWS (Freckelton+2024, Davis+2026).** Our zero point agrees to +0.01 to +0.03 dex. The per-star
  scatter is large (0.17–0.25 dex) but mostly within the published errors; Nick's independent pipeline
  disagrees with the published values in the same way.

## Data

The spectra and Nick's data tree (`/cluster/tufts/martinlab/ndahle01/metallicity`, about 50 GB) are **not** in
this repository; the scripts read them in place on Pax. The repository holds only code, small reference
tables and the final per-star results.

## Credits

- PAWS: A. Freckelton et al. 2024 (github.com/alixviolet/PAWS). The line masks in `paws_replication/paws_masks/`
  come from that repository.
- iSpec: S. Blanco-Cuaresma 2014, 2019.
- Co-adds and ARES+MOOG metallicities: Nick Dahlen (Martin lab, Tufts).
- Published EBLM parameters: Davis et al. 2026 (EBLM XIX), Freckelton et al. 2024 (BEBOP V), Swayne et al. 2025
  (EBLM XIV).
