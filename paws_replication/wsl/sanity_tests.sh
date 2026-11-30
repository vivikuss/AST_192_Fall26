#!/usr/bin/env bash
# Sanity-test PAWS prep+EW on iSpec's bundled spectra of stars with well-known parameters.
#   Sun (NARVAL, R~65000 -> PAWS SOPHIE mask), Procyon (HARPS, R=115000 -> PAWS HARPS mask)
# Each runs with the WIDTH9 and the SPECTRUM EW solvers.
REPO=/mnt/c/Users/blaze/OneDrive/Documents/HW-Fa26/AST_192_Fall26
PY=$HOME/miniforge3/envs/paws/bin/python
EX=$HOME/iSpec/input/spectra/examples
export OMP_NUM_THREADS=1
run() { # name spectrum R code
  out=$REPO/paws_replication/runs/sanity/$1_$4; mkdir -p "$out"
  $PY $REPO/paws_replication/paws_headless.py --ispec-dir $HOME/iSpec --spectrum "$2" --outdir "$out" \
      --resolution $3 --ew-code $4 --stages prep,ew > "$out/stdout.log" 2>&1
  echo "$1 $4 rc=$?"
}
run sun     $EX/NARVAL_Sun_Vesta-1.txt.gz 65000  width &
run sun     $EX/NARVAL_Sun_Vesta-1.txt.gz 65000  spectrum &
run procyon $EX/HARPS.GBOG_Procyon.txt.gz 115000 width &
wait
run procyon $EX/HARPS.GBOG_Procyon.txt.gz 115000 spectrum
