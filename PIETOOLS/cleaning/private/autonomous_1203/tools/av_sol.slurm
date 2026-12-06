#!/bin/bash
#SBATCH --job-name=av
#SBATCH --partition=public
#SBATCH --cpus-per-task=32
#SBATCH --mem=256G
#SBATCH --time=07:00:00
#SBATCH --output=/scratch/mpeet/pietools/auto1203/logs/%x_%j.out
# One variant of the autonomous run of 12/03/2026: sbatch --export=ALL,AV_TAG=<tag> [--mem=.. --time=..] av_sol.slurm
set -u
echo "=== node $(hostname) job $SLURM_JOB_ID cpus $SLURM_CPUS_PER_TASK tag ${AV_TAG:-unset} started $(date -Is)"
module purge
module load matlab/2025b || echo "module load failed; using the install path"
command -v matlab >/dev/null 2>&1 || export PATH=/packages/apps/matlab/r2025b/bin:$PATH
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK
export MATLAB_PREFDIR=${TMPDIR:-/tmp}/mlprefs_$SLURM_JOB_ID; mkdir -p "$MATLAB_PREFDIR"
export MOSEKLM_LICENSE_FILE=$HOME/mosek/mosek.lic
cd /scratch/mpeet/pietools/auto1203
matlab -nodisplay -nosplash -batch "maxNumCompThreads($SLURM_CPUS_PER_TASK); run('/scratch/mpeet/pietools/auto1203/av_sol.m')"
echo "=== matlab exit $? finished $(date -Is)"
