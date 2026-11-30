#!/bin/bash
# Slurm array: one PAWS fit per co-add from Nick's archive. Submit from the directory that holds
# paws_replication/:
#   TASKS=$PROOT/tasks_bench.tsv sbatch --array=1-$(grep -vc '^#' $PROOT/tasks_bench.tsv) paws_replication/nick/paws_nick_array.sbatch
# Knobs (FIXLOGG, INITTEFF, RUNTAG, EXTRA, FORCE, ...) are passed through from your environment;
# see run_paws_one.sh.
#SBATCH --job-name=paws_nick
#SBATCH --partition=batch
#SBATCH --cpus-per-task=1          # iSpec/SPECTRUM is single-threaded
#SBATCH --mem=8G                   # 3G was OOM-killed in prep on Pax (2026-11-07)
#SBATCH --time=10:00:00            # 2-6 h per fit in earlier PAWS runs; adjust after the benchmark
#SBATCH --output=paws_replication/nick/logs/%A_%a.out

set -u
export PROOT=${PROOT:-/cluster/tufts/martinlab/$USER/paws_nick}
bash "$SLURM_SUBMIT_DIR/paws_replication/nick/run_paws_one.sh" "$SLURM_ARRAY_TASK_ID"
