#!/bin/bash
# Slurm job array: one PAWS run (prep + EW + synthesis) per spectrum.
# Submit from the project root:
#   N=$(wc -l < paws_replication/cluster/targets_all.txt)
#   sbatch --array=1-$N%100 paws_replication/cluster/paws_array.sbatch
# (%100 = at most 100 running at once; adjust to your allocation.)
#SBATCH --job-name=paws
#SBATCH --partition=batch          # Tufts HPC general partition; change if your account uses another
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G                   # 3G was OOM-killed in the prep stage on Pax (2026-11-07)
#SBATCH --time=08:00:00            # ~2 h per star on a laptop core; generous margin
#SBATCH --output=paws_replication/cluster/logs/%A_%a.out

set -u
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PROJ=${SLURM_SUBMIT_DIR}
LIST=${TARGETS:-$PROJ/paws_replication/cluster/targets_all.txt}
STAGES=${STAGES:-prep,ew,synth}
EXTRA=${EXTRA:-}   # extra paws_headless.py flags, e.g. EXTRA=--fix-mh (outputs get a _fixmh tag)
LOGTAG=$(echo "$EXTRA" | tr -dc 'a-z')
LOG=stdout${LOGTAG:+_$LOGTAG}.log   # keep variant runs from overwriting the main stdout.log
PY=$HOME/miniforge3/envs/paws/bin/python

read -r name spec out R < <(grep -v '^#' "$LIST" | sed -n "${SLURM_ARRAY_TASK_ID}p")
mkdir -p "$PROJ/$out"
echo "$(date) task $SLURM_ARRAY_TASK_ID: $name R=$R stages=$STAGES extra=$EXTRA"
# Work in node-local scratch so SPECTRUM temp files don't hammer the shared filesystem
export TMPDIR=${TMPDIR:-/tmp}/paws_${SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID}; mkdir -p "$TMPDIR"
$PY "$PROJ/paws_replication/paws_headless.py" --ispec-dir "$HOME/iSpec" \
    --spectrum "$PROJ/$spec" --outdir "$PROJ/$out" --resolution "$R" \
    --ew-code width --stages "$STAGES" $EXTRA > "$PROJ/$out/$LOG" 2>&1
rc=$?
rm -rf "$TMPDIR"
echo "$(date) $name rc=$rc"
exit $rc
