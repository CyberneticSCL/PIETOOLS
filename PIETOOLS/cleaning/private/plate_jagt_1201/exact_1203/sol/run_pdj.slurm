#!/bin/bash
#SBATCH --job-name=pdj
#SBATCH --partition=highmem
#SBATCH --cpus-per-task=64
#SBATCH --mem=600G
#SBATCH --time=3-00:00:00
#SBATCH --output=/scratch/mpeet/pietools/platedj/logs/%x_%j.out
# The clamped plate of D. Jagt on origin/master (12/03/2026):
#   sbatch --export=ALL,PDJ_LABEL=<label> run_pdj.slurm
# 12/03 16:20: highmem, 600G (was public, 384G): the Schur complement of the
# as-written program, scaled from 76 GiB at m 117k (12/01), is 172-345 GiB.
set -u
echo "=== node $(hostname) job $SLURM_JOB_ID cpus $SLURM_CPUS_PER_TASK label ${PDJ_LABEL:-unset} started $(date -Is)"
module purge
module load matlab/2025b || echo "module load failed; using the install path"
command -v matlab >/dev/null 2>&1 || export PATH=/packages/apps/matlab/r2025b/bin:$PATH
echo "=== matlab: $(command -v matlab)"
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK
export MATLAB_PREFDIR=${TMPDIR:-/tmp}/mlprefs_$SLURM_JOB_ID; mkdir -p "$MATLAB_PREFDIR"
export MOSEKLM_LICENSE_FILE=$HOME/mosek/mosek.lic
cd /scratch/mpeet/pietools/platedj/tools
matlab -nodisplay -nosplash -batch "maxNumCompThreads($SLURM_CPUS_PER_TASK); run('/scratch/mpeet/pietools/platedj/sol/sol_pdj.m')"
echo "=== matlab exit $? finished $(date -Is)"
