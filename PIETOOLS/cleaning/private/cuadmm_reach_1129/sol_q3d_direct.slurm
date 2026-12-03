#!/bin/bash
#SBATCH --job-name=q3d_N1_direct
#SBATCH --account=grp_mpeet
#SBATCH --partition=public
#SBATCH --qos=public
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=96G
#SBATCH --gres=gpu:a100:1
#SBATCH --time=10:00:00
#SBATCH --output=/scratch/mpeet/pietools/reach_1130/logs/%x_%j.out
# sol_q3d_direct.slurm (reach study, Sol, 11/30/2026; job 1, third attempt):
# cuADMM (copy cuADMM_chol: allocate_size_t fix, CHOLMOD with METIS, supernodal
# setup with final_resymbol) run directly on the problem files that job 2714052
# exported for the one-field 3-D 'Q' program (tmp/2714052/cr_sol_hs3d_N1_Q: m
# 120,749, nnz(At) 186,091,580). No MATLAB: the exported files are the program;
# dump_sol 1 writes X_opt, y_opt, S_opt there for an a-posteriori check.
# Cap 12,000 iterations (2-D 'Q' converged in 7,700-8,300).
set -u
R=/scratch/mpeet/pietools/reach_1130
D=$R/tmp/2714052/cr_sol_hs3d_N1_Q
EXE=/scratch/mpeet/pietools/solvers/cuADMM_chol/build_sol/cuadmm_exe
module purge
module load gcc/13.4.0 openblas/0.3.30 nvhpc/25.7-cuda-12.9-nompi
export OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK}
echo "=== node $(hostname) job ${SLURM_JOB_ID} start $(date -Is)"
nvidia-smi -L
ldd "$EXE" | grep -i cholmod
[ -x "$EXE" ] && [ -f "$D/At.txt" ] || { echo "FAIL: no $EXE or no $D/At.txt"; exit 1; }
nvidia-smi --query-gpu=timestamp,memory.used,utilization.gpu --format=csv,noheader -l 30 \
    > "$R/logs/gpu_${SLURM_JOB_ID}.csv" &
GPUMON=$!
LOG=$R/logs/q3d_direct_${SLURM_JOB_ID}_cuadmm.log
CUADMM_CHOL=superresym "$EXE" "$D/" 1e-6 12000 15 1 > "$LOG" 2>&1
rc=$?
kill $GPUMON 2>/dev/null
echo "=== cuadmm exit ${rc} $(date -Is)"
grep -h "CUADMM_TIMING\|CHOL" "$LOG"
tail -5 "$LOG"
exit ${rc}
