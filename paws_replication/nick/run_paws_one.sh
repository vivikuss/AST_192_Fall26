#!/usr/bin/env bash
# Run PAWS (paws_headless.py) on one line of a ZASPE-style task list (from paws_replication/nick/make_tasks.py):
#   bash run_paws_one.sh <line number among non-# lines>
# Columns: target sample inst R coadd_path fixG efixG teff_prior flag
# Environment knobs (with defaults):
#   PROOT=/cluster/tufts/martinlab/$USER/paws_nick   TASKS=$PROOT/tasks.tsv
#   FIXLOGG=1 (hold log g at the task's fixG; 0 = free, as in upstream PAWS)
#   INITTEFF=1 (start from the TIC Teff in the task list)
#   FIXTEFF=0  (1 = hold Teff at the task list's Teff, i.e. TIC unless make_tasks used another --teff-col)
#   SYNTH_MAXITER=15 (synthesis iteration cap; upstream PAWS and the first benchmark used 6)
#   STAGES=prep,ew,synth   EWCODE=width   WMIN=500 WMAX=630 (nm; co-adds span 500-630)
#   EXTRA=''  (extra paws_headless.py flags, e.g. --fix-mh)   RUNTAG=''   FORCE=0
#   ISPEC=$HOME/iSpec   PY=$HOME/miniforge3/envs/paws/bin/python
set -uo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
N=${1:?line number}
PROOT=${PROOT:-/cluster/tufts/martinlab/$USER/paws_nick}
TASKS=${TASKS:-$PROOT/tasks.tsv}
FIXLOGG=${FIXLOGG:-1}; INITTEFF=${INITTEFF:-1}; FIXTEFF=${FIXTEFF:-0}; SYNTH_MAXITER=${SYNTH_MAXITER:-15}
STAGES=${STAGES:-prep,ew,synth}; EWCODE=${EWCODE:-width}; WMIN=${WMIN:-500}; WMAX=${WMAX:-630}
EXTRA=${EXTRA:-}; RUNTAG=${RUNTAG:-}; FORCE=${FORCE:-0}
ISPEC=${ISPEC:-$HOME/iSpec}; PY=${PY:-$HOME/miniforge3/envs/paws/bin/python}

# (empty fields -> '-' first: `read` with IFS=tab would merge them and shift the columns)
IFS=$'\t' read -r target sample inst R coadd fixG efixG teff flag < <(grep -v '^#' "$TASKS" | sed -n "${N}p" \
  | sed -e 's/\t\t/\t-\t/g' -e 's/\t\t/\t-\t/g' -e 's/\t$/\t-/')
[ -n "${target:-}" ] || { echo "no task on line $N of $TASKS"; exit 2; }
name=$(echo "$target" | tr ' /' '__')__${inst}_R${R}
OUT=$PROOT/runs${RUNTAG:+_$RUNTAG}/$name
mkdir -p "$OUT"

if [ "$FORCE" != 1 ] && ls "$OUT"/params_synth_pipeline*.csv >/dev/null 2>&1 && [[ "$STAGES" == *synth* ]]; then
  echo "$name already done, skipping (FORCE=1 to redo)"; exit 0
fi

ARGS=(--ispec-dir "$ISPEC" --spectrum "$coadd" --outdir "$OUT" --resolution "$R"
      --wmin "$WMIN" --wmax "$WMAX" --ew-code "$EWCODE" --stages "$STAGES" --clean-coadd
      --synth-maxiter "$SYNTH_MAXITER")
[ "$FIXLOGG" = 1 ] && [ "${fixG%%.*}" != "-1" ] && ARGS+=(--fix-logg "$fixG")
if [ -n "$teff" ] && [ "$teff" != "-" ]; then
  if [ "$FIXTEFF" = 1 ]; then ARGS+=(--fix-teff "$teff")
  elif [ "$INITTEFF" = 1 ]; then ARGS+=(--init-teff "$teff"); fi
elif [ "$FIXTEFF" = 1 ]; then
  echo "FIXTEFF=1 but no Teff for $name in the task list"; exit 4
fi
echo "$(date) task $N: $name sample=$sample R=$R fixG=$fixG Teff0=$teff flag=$flag"
echo "args: ${ARGS[*]} $EXTRA"

export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg
# node-local scratch so SPECTRUM temp files don't hammer the shared filesystem
export TMPDIR=${TMPDIR:-/tmp}/paws_${SLURM_JOB_ID:-x}_${SLURM_ARRAY_TASK_ID:-$N}; mkdir -p "$TMPDIR"
t0=$(date +%s)
"$PY" "$HERE/../paws_headless.py" "${ARGS[@]}" $EXTRA > "$OUT/stdout.log" 2>&1
rc=$?
rm -rf "$TMPDIR"
echo "$(date) $name rc=$rc  $(( ($(date +%s)-t0)/60 )) min"
tail -3 "$OUT/stdout.log"
exit $rc
