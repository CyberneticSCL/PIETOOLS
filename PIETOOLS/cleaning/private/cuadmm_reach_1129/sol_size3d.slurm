#!/bin/bash
#SBATCH --job-name=size3d_N2_Q
#SBATCH --account=grp_mpeet
#SBATCH --partition=public
#SBATCH --qos=public
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=256G
#SBATCH --time=02:30:00
#SBATCH --output=/scratch/mpeet/pietools/reach_1130/logs/%x_%j.out
# sol_size3d.slurm (reach study, Sol, 11/30/2026; job 2): builds and exports
# the two-field coupled 3-D 'Q' program (library example; cr_lists
# 'sol_dump3d_N2_Q', no solve) and counts the entries of the Cholesky factor of
# A A' that cuADMM would form (cr_fill: COLAMD + SYMBFACT, within 2% of
# CHOLMOD on the 3-D programs of 11/29). Projected: m ~480k, ~1e10 entries.
set -u
R=/scratch/mpeet/pietools/reach_1130
H=$R/PIETOOLS/cleaning/private/cuadmm_reach_1129
module purge
module load gcc/13.4.0 nvhpc/25.7-cuda-12.9-nompi
export CUADMM_SEDUMI=/scratch/mpeet/pietools/solvers/SeDuMi_1_3
# cr_run puts the work folder (~25 GB of text) in tempdir: scratch, not /tmp
export TMP=$R/tmp/${SLURM_JOB_ID}
export TMPDIR=$TMP TEMP=$TMP
mkdir -p "$TMP"
echo "=== node $(hostname) job ${SLURM_JOB_ID} start $(date -Is)"
/packages/apps/matlab/r2025b/bin/matlab -nodisplay -nosplash -batch "addpath('$H'); disp(tempdir); cr_batch('sol_dump3d_N2_Q'); cr_fill({'sol_dump_lib3d_coupled_Q'})"
rc=$?
echo "=== matlab exit ${rc} $(date -Is)"
exit ${rc}
