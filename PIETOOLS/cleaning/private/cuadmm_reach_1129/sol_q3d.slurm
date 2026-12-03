#!/bin/bash
#SBATCH --job-name=q3d_N1
#SBATCH --account=grp_mpeet
#SBATCH --partition=public
#SBATCH --qos=public
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=128G
#SBATCH --gres=gpu:a100:1
#SBATCH --time=10:00:00
#SBATCH --output=/scratch/mpeet/pietools/reach_1130/logs/%x_%j.out
# sol_q3d.slurm (reach study, Sol, 11/30/2026; job 1): cr_batch('sol_q3d_N1'),
# the one-field 3-D 'Q' program through cuADMM on a full A100 80 GB, setup by
# the supernodal factorization with final_resymbol (cuadmm_superresym.sh).
# Submitted afterok on job 0, which builds that executable.
# Expected ~4.5-6 h: 1.6-2.0 s per pass over the 1.59e9-entry factor plus the
# GPU eigendecompositions, ~8,000 iterations (2-D 'Q'); cap 12,000 iterations.
set -u
R=/scratch/mpeet/pietools/reach_1130
H=$R/PIETOOLS/cleaning/private/cuadmm_reach_1129
module purge
module load gcc/13.4.0 openblas/0.3.30 nvhpc/25.7-cuda-12.9-nompi
# MATLAB's system() puts its own libstdc++ first; cuadmm_sedumi runs the
# executable with this path instead (GLIBCXX_3.4.32, job 64075050)
export CUADMM_LD_LIBRARY_PATH="$LD_LIBRARY_PATH"
export CUADMM_SEDUMI=/scratch/mpeet/pietools/solvers/SeDuMi_1_3
export OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK}
# cr_run puts the work folder (6.2 GB of text) in tempdir: scratch, not /tmp
export TMP=$R/tmp/${SLURM_JOB_ID}
export TMPDIR=$TMP TEMP=$TMP
mkdir -p "$TMP"
echo "=== node $(hostname) job ${SLURM_JOB_ID} start $(date -Is)"
nvidia-smi -L
nvidia-smi --query-gpu=name,memory.total --format=csv
EXE=/scratch/mpeet/pietools/solvers/cuADMM_chol/build_sol/cuadmm_exe
[ -x "$EXE" ] || { echo "FAIL: no $EXE"; exit 1; }
# GPU memory (MiB) and utilisation (%), every 30 s
nvidia-smi --query-gpu=timestamp,memory.used,utilization.gpu --format=csv,noheader -l 30 \
    > "$R/logs/gpu_${SLURM_JOB_ID}.csv" &
GPUMON=$!
/packages/apps/matlab/r2025b/bin/matlab -nodisplay -nosplash -batch "addpath('$H'); disp(tempdir); cr_batch('sol_q3d_N1')"
rc=$?
kill $GPUMON 2>/dev/null
echo "=== matlab exit ${rc} $(date -Is)"
exit ${rc}
