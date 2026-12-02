#!/bin/bash
# sol_submit_many.sh: run on Sol as
#   ssh sol bash -s -- <cpus> <memG> <hours> <label> [<label> ...] < sol_submit_many.sh
# one job per label, all with the same resources.
CPUS="$1"; MEM="$2"; HOURS="$3"; shift 3
cd /scratch/mpeet/pietools/nd1130/jobs || exit 1
sed -i 's/\r$//' run_nd.slurm sol_study.m study3d.m
for LABEL in "$@"; do
  jid=$(sbatch --parsable --export=ALL,ND_LABEL=$LABEL --cpus-per-task=$CPUS --mem=${MEM}G --time=${HOURS}:00:00 run_nd.slurm 2>/dev/null)
  echo "SUBMITTED $jid $LABEL cpus $CPUS mem ${MEM}G time ${HOURS}h"
done
squeue -u mpeet -o '%.10i %.14j %.2t %.10M %.6C %.8m %R' | head -40
