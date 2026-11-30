#!/usr/bin/env bash
# Run PAWS (headless) on a list of targets inside WSL.
# usage: run_batch.sh <targets.txt> [n_parallel] [extra args for paws_headless.py...]
# targets.txt lines: <name> <spectrum_path_relative_to_repo> <outdir_relative_to_repo> <resolution>
set -u
REPO=/mnt/c/Users/blaze/OneDrive/Documents/HW-Fa26/AST_192_Fall26
PY=$HOME/miniforge3/envs/paws/bin/python
LIST=$1; NPAR=${2:-3}; shift; shift || true
EXTRA="$*"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
run_one() {
  name=$1; spec=$2; out=$3; R=$4
  mkdir -p "$REPO/$out"
  start=$(date +%s)
  $PY "$REPO/paws_replication/paws_headless.py" --ispec-dir "$HOME/iSpec" \
      --spectrum "$REPO/$spec" --outdir "$REPO/$out" --resolution "$R" \
      --ew-code width $EXTRA > "$REPO/$out/stdout.log" 2>&1
  rc=$?
  echo "$(date +%T) $name rc=$rc $(( $(date +%s) - start ))s"
}
export -f run_one; export REPO PY EXTRA
grep -v '^#' "$LIST" | xargs -P "$NPAR" -L 1 bash -c 'run_one "$@"' _
