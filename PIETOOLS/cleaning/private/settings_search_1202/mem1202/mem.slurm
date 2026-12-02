#!/bin/bash
#SBATCH --partition=public
#SBATCH --output=/scratch/mpeet/pietools/srch1202/mem1202/%x_%j.out
# One library case for its peak memory: sbatch --job-name=mem<ID> --export=ALL,MEM_ID=<id>,MEM_FN=<file> mem.slurm
set -u
echo "=== node $(hostname) job $SLURM_JOB_ID cpus $SLURM_CPUS_PER_TASK case $MEM_ID started $(date -Is)"
module purge
module load matlab/2025b || echo "module load failed; using the install path"
command -v matlab >/dev/null 2>&1 || export PATH=/packages/apps/matlab/r2025b/bin:$PATH
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK
export MATLAB_PREFDIR=${TMPDIR:-/tmp}/mlprefs_$SLURM_JOB_ID; mkdir -p "$MATLAB_PREFDIR"
export MOSEKLM_LICENSE_FILE=$HOME/mosek/mosek.lic
cd /scratch/mpeet/pietools/srch1202/mem1202
matlab -nodisplay -nosplash -batch "maxNumCompThreads($SLURM_CPUS_PER_TASK); run('/scratch/mpeet/pietools/srch1202/mem1202/mem_lib.m')"
echo "=== matlab exit $? finished $(date -Is)"
