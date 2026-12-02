#!/bin/bash
#SBATCH --partition=public
#SBATCH --output=/scratch/mpeet/pietools/srch1202/%x_%j.out
# One settings-search session (README.md):
#   sbatch --job-name=<tag> --cpus-per-task=N --mem=MG --time=H:00:00 \
#     --export=ALL,SRCH_TAG=<tag>,SRCH_KEYS=<k1,k2>,SRCH_MCAP=<m>,SRCH_STOPMIN=<min> srch.slurm
# SRCH_SCRIPT=srch_setup.m runs the catalog build instead.
set -u
echo "=== node $(hostname) job $SLURM_JOB_ID cpus $SLURM_CPUS_PER_TASK tag ${SRCH_TAG:-} keys ${SRCH_KEYS:-} started $(date -Is)"
module purge
module load matlab/2025b || echo "module load failed; using the install path"
command -v matlab >/dev/null 2>&1 || export PATH=/packages/apps/matlab/r2025b/bin:$PATH
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK
export MATLAB_PREFDIR=${TMPDIR:-/tmp}/mlprefs_$SLURM_JOB_ID; mkdir -p "$MATLAB_PREFDIR"
export MOSEKLM_LICENSE_FILE=$HOME/mosek/mosek.lic
cd /scratch/mpeet/pietools/srch1202
matlab -nodisplay -nosplash -batch "maxNumCompThreads($SLURM_CPUS_PER_TASK); run('/scratch/mpeet/pietools/srch1202/${SRCH_SCRIPT:-srch_run.m}')"
echo "=== matlab exit $? finished $(date -Is)"
