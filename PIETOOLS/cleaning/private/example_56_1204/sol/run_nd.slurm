#!/bin/bash
#SBATCH --job-name=nd56
#SBATCH --partition=public
#SBATCH --cpus-per-task=32
#SBATCH --mem=160G
#SBATCH --time=0-04:00:00
#SBATCH --output=/scratch/mpeet/pietools/nd56/logs/%x_%j.out
# Example 56 and controls with the slack-cap fix of 12/04/2026:
#   sbatch --export=ALL,ND_LABEL=<label> run_nd.slurm
set -u
echo "=== node $(hostname) job $SLURM_JOB_ID cpus $SLURM_CPUS_PER_TASK label ${ND_LABEL:-unset} started $(date -Is)"
module purge
module load matlab/2025b || echo "module load failed; using the install path"
command -v matlab >/dev/null 2>&1 || export PATH=/packages/apps/matlab/r2025b/bin:$PATH
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK
export MATLAB_PREFDIR=${TMPDIR:-/tmp}/mlprefs_$SLURM_JOB_ID; mkdir -p "$MATLAB_PREFDIR"
export MOSEKLM_LICENSE_FILE=$HOME/mosek/mosek.lic
cd /scratch/mpeet/pietools/nd56/tools
matlab -nodisplay -nosplash -batch "maxNumCompThreads($SLURM_CPUS_PER_TASK); run('/scratch/mpeet/pietools/nd56/sol/sol_nd.m')"
echo "=== matlab exit $? finished $(date -Is)"
