#!/bin/bash
#SBATCH --job-name=lib2d
#SBATCH --partition=public
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=04:00:00
#SBATCH --output=/scratch/mpeet/pietools/nd1130/jobs/%x_%j.out
# One case of the 3-D settings matrix: sbatch --export=ALL,ND_LABEL=<label> [--cpus-per-task=N --mem=MG --time=H:00:00] run_lib2d.slurm
set -u
echo "=== node $(hostname) job $SLURM_JOB_ID cpus $SLURM_CPUS_PER_TASK label ${ND_LABEL:-unset} started $(date -Is)"
module purge
module load matlab/2025b || echo "module load failed; using the install path"
command -v matlab >/dev/null 2>&1 || export PATH=/packages/apps/matlab/r2025b/bin:$PATH
echo "=== matlab: $(command -v matlab)"
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK
export MATLAB_PREFDIR=${TMPDIR:-/tmp}/mlprefs_$SLURM_JOB_ID; mkdir -p "$MATLAB_PREFDIR"
export MOSEKLM_LICENSE_FILE=$HOME/mosek/mosek.lic
cd /scratch/mpeet/pietools/nd1130/jobs
matlab -nodisplay -nosplash -batch "maxNumCompThreads($SLURM_CPUS_PER_TASK); run('/scratch/mpeet/pietools/nd1130/jobs/sol_lib2d.m')"
echo "=== matlab exit $? finished $(date -Is)"
