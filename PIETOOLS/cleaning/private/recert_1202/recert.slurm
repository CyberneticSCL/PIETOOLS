#!/bin/bash
#SBATCH --partition=public
#SBATCH --output=/scratch/mpeet/pietools/srch1202/recert1202/%x_%j.out
# One recertification case: sbatch --job-name=rc_<kind> --export=ALL,RC_KIND=<kind> recert.slurm
set -u
echo "=== node $(hostname) job $SLURM_JOB_ID cpus $SLURM_CPUS_PER_TASK kind $RC_KIND started $(date -Is)"
module purge
module load matlab/2025b || echo "module load failed; using the install path"
command -v matlab >/dev/null 2>&1 || export PATH=/packages/apps/matlab/r2025b/bin:$PATH
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK
export MATLAB_PREFDIR=${TMPDIR:-/tmp}/mlprefs_$SLURM_JOB_ID; mkdir -p "$MATLAB_PREFDIR"
export MOSEKLM_LICENSE_FILE=$HOME/mosek/mosek.lic
cd /scratch/mpeet/pietools/srch1202/recert1202
matlab -nodisplay -nosplash -batch "maxNumCompThreads($SLURM_CPUS_PER_TASK); addpath('/scratch/mpeet/pietools/srch1202/recert1202'); recert_run('$RC_KIND')"
echo "=== matlab exit $? finished $(date -Is)"
