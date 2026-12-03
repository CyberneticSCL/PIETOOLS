#!/bin/bash
#SBATCH --job-name=ss_metis_build
#SBATCH --account=grp_mpeet
#SBATCH --partition=public
#SBATCH --qos=public
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=00:45:00
#SBATCH --output=/scratch/mpeet/pietools/reach_1130/logs/%x_%j.out
# sol_build_ss_metis.slurm (reach study, Sol, 11/30/2026): SuiteSparse v7.8.3, the
# source of 09/21, with CHOLMOD_PARTITION=ON (METIS nested dissection) into
# solvers/prefix_metis. solvers/prefix (no METIS), which the 09/21 cuADMM build
# links, is untouched. Why: with AMD alone the factor of A A' of the one-field
# 3-D 'Q' program counts 1.91e9 entries and the supernodal analysis returns no
# factor in int32; the COLAMD count is 1.59e9, and on the 3-D programs of 11/29
# the workstation CHOLMOD (with METIS) matched nested dissection.
set -euo pipefail
PREFIX=/scratch/mpeet/pietools/solvers/prefix_metis
SRC=/scratch/mpeet/pietools/solvers/src/SuiteSparse
module purge
module load cmake/3.30.2
module load gcc/13.4.0
module load openblas/0.3.30
echo "=== node $(hostname) job ${SLURM_JOB_ID} start $(date -Is)"
cd "$SRC"
echo "=== at $(git describe --tags --always)"
rm -rf build_metis
cmake -S . -B build_metis \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_INSTALL_PREFIX="$PREFIX" \
    -DSUITESPARSE_ENABLE_PROJECTS="suitesparse_config;amd;camd;colamd;ccolamd;cholmod" \
    -DBUILD_SHARED_LIBS=ON \
    -DBUILD_STATIC_LIBS=OFF \
    -DSUITESPARSE_USE_CUDA=OFF \
    -DCHOLMOD_PARTITION=ON \
    -DBLA_VENDOR=OpenBLAS \
    -DSUITESPARSE_USE_STRICT=OFF
cmake --build build_metis -j "${SLURM_CPUS_PER_TASK}"
cmake --install build_metis
LIBDIR="$PREFIX/lib64"; [ -d "$LIBDIR" ] || LIBDIR="$PREFIX/lib"
ls -la "$LIBDIR"/libcholmod*
echo "=== METIS symbols in libcholmod: $(nm -D "$LIBDIR/libcholmod.so" | grep -ci metis)"
objdump -p "$LIBDIR/libcholmod.so" | grep NEEDED
if objdump -p "$LIBDIR/libcholmod.so" | grep -qi lapack64; then echo "SUITESPARSE_ABI_FAIL: lapack64"; exit 1; fi
echo "SUITESPARSE_METIS_BUILD_OK $(date -Is)"
