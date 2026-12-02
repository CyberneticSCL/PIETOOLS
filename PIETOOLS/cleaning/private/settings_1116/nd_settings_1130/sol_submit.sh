#!/bin/bash
# sol_submit.sh: run on Sol as `ssh sol bash -s -- <label> [cpus] [memG] [hours] < sol_submit.sh`
# after study3d.m, sol_study.m and run_nd.slurm were copied to nd1130/jobs.
LABEL="$1"; CPUS="${2:-16}"; MEM="${3:-48}"; HOURS="${4:-2}"
cd /scratch/mpeet/pietools/nd1130/jobs || exit 1
sed -i 's/\r$//' run_nd.slurm sol_study.m study3d.m
jid=$(sbatch --parsable --export=ALL,ND_LABEL=$LABEL --cpus-per-task=$CPUS --mem=${MEM}G --time=${HOURS}:00:00 run_nd.slurm)
echo "SUBMITTED $jid $LABEL cpus $CPUS mem ${MEM}G time ${HOURS}h"
squeue -u mpeet -o '%.10i %.9P %.14j %.2t %.10M %.6C %.8m %R'
