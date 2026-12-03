#!/bin/bash
#SBATCH --job-name=cuadmm_chol_build
#SBATCH --account=grp_mpeet
#SBATCH --partition=public
#SBATCH --qos=public
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --output=/scratch/mpeet/pietools/reach_1130/logs/%x_%j.out
# sol_build_chol.slurm (reach study, Sol, 11/30/2026; job 0): builds the copy
# /scratch/mpeet/pietools/solvers/cuADMM_chol, which is the Sol source of 09/21
# with the cholesky_cpu.h of the workstation copy ~/cuADMM_chol (CUADMM_CHOL
# selects simplicial, super, superkeep or superresym), into
# cuADMM_chol/build_sol with the 09/21 recipe build_cuadmm.sh. No GPU: nvcc
# cross-compiles. ~/solvers/cuADMM/build_sol, the build of 09/21, is untouched.
set -u
echo "=== node $(hostname) job ${SLURM_JOB_ID} start $(date -Is)"
export SRCDIR=/scratch/mpeet/pietools/solvers/cuADMM_chol
export BUILD=${SRCDIR}/build_sol
export JOBS=${SLURM_CPUS_PER_TASK}
bash /scratch/mpeet/pietools/solvers/build_cuadmm.sh
rc=$?
echo "=== build exit ${rc} $(date -Is)"
exit ${rc}
