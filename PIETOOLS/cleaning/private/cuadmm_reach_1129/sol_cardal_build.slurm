#!/bin/bash
#SBATCH --job-name=cardal_build
#SBATCH --account=grp_mpeet
#SBATCH --partition=public
#SBATCH --qos=public
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --output=/scratch/mpeet/pietools/reach_1130/logs/%x_%j.out
# sol_cardal_build.slurm (reach study, Sol, 12/01/2026; maintainer: "run CARDAL on Sol"): builds
# CARDAL a4347f3f (git archive), the commit of the workstation binary ~/solvers/CARDAL/build_rel
# that ran the 2-D head-to-head and the 3-D probe. As there: single GPU (ENABLE_MPI OFF), Release.
# Differs only where the platform requires: sm_80 (A100); matio OFF (the run reads SDPA;
# mat_parser.c guards matio with USE_MATIO); QUBO OFF (not part of the cardal CLI). No GPU
# requested: nvcc cross-compiles. Toolchain of the cuADMM_chol build: nvcc only under
# $NVHPC_ROOT, and the nvhpc module exports CC/CXX, which CMake would honour (unset).
set -u
C=/scratch/mpeet/pietools/reach_1130/cardal
module purge
module load gcc/13.4.0 nvhpc/25.7-cuda-12.9-nompi
module load cmake/3.30.2 2>/dev/null || module load cmake
unset CC CXX FC F77 F90 CPP
NVCC=$NVHPC_ROOT/cuda/12.9/bin/nvcc
ML="$NVHPC_ROOT/math_libs/12.9/lib64;$NVHPC_ROOT/math_libs/lib64"     # cublas/cusparse/curand live here under NVHPC
echo "=== node $(hostname) job ${SLURM_JOB_ID} start $(date -Is)"
cmake --version | head -1; $NVCC --version | tail -1; g++ --version | head -1
rm -rf $C/build
cmake -S $C/src -B $C/build -DCMAKE_BUILD_TYPE=Release -DENABLE_MPI=OFF -DENABLE_MATIO=OFF \
    -DCARDAL_BUILD_QUBO=OFF -DCMAKE_CUDA_ARCHITECTURES=80 -DCMAKE_CUDA_COMPILER=$NVCC \
    -DCUDAToolkit_ROOT=$NVHPC_ROOT/cuda/12.9 -DCMAKE_LIBRARY_PATH="$ML" \
    -DCMAKE_C_COMPILER=$(command -v gcc) -DCMAKE_CXX_COMPILER=$(command -v g++) \
    -DCMAKE_CUDA_HOST_COMPILER=$(command -v g++) || { echo "=== CONFIGURE FAILED"; exit 2; }
cmake --build $C/build --target cardal -j ${SLURM_CPUS_PER_TASK} || { echo "=== BUILD FAILED"; exit 3; }
ldd $C/build/cardal | grep -E "not found|cublas|cusparse|curand|cudart|libz|stdc"
ldd $C/build/cardal | grep -q "not found" && { echo "=== UNRESOLVED LIBRARIES"; exit 4; }
echo "=== build done $(date -Is)"
