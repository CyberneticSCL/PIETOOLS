#!/bin/bash
#SBATCH --output=/scratch/mpeet/pietools/srch1202/mem1202/%x_%j.out
# Library cases in sequence, one job step each, so sacct gives the peak
# memory (MaxRSS) of every case: sbatch --job-name=<name> --export=ALL,MEM_LIST=<file> memseq.slurm
set -u
module purge
module load matlab/2025b || echo "module load failed; using the install path"
command -v matlab >/dev/null 2>&1 || export PATH=/packages/apps/matlab/r2025b/bin:$PATH
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK
export MOSEKLM_LICENSE_FILE=$HOME/mosek/mosek.lic
cd /scratch/mpeet/pietools/srch1202/mem1202
while IFS='|' read id fn; do
  export MEM_ID=$id MEM_FN=$fn MATLAB_PREFDIR=${TMPDIR:-/tmp}/mlprefs_${SLURM_JOB_ID}_$id; mkdir -p "$MATLAB_PREFDIR"
  echo "=== case $id start $(date -Is)"
  srun --ntasks=1 --cpus-per-task=$SLURM_CPUS_PER_TASK -J case$id matlab -nodisplay -nosplash -batch "maxNumCompThreads($SLURM_CPUS_PER_TASK); run('/scratch/mpeet/pietools/srch1202/mem1202/mem_lib.m')" < /dev/null > log_$id.txt 2>&1
  echo "=== case $id end $(date -Is) exit $?"
done < "$MEM_LIST"
