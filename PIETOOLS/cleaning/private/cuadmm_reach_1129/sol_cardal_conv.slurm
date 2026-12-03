#!/bin/bash
#SBATCH --job-name=cardal_conv
#SBATCH --account=grp_mpeet
#SBATCH --partition=public
#SBATCH --qos=public
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:30:00
#SBATCH --output=/scratch/mpeet/pietools/reach_1130/logs/%x_%j.out
# sol_cardal_conv.slurm (reach study, Sol, 12/01/2026): the SDPA file for CARDAL, made from the
# cuADMM input of job 2714346 (tmp/2714052/cr_sol_hs3d_N1_Q), so that CARDAL and cuADMM solve the
# same files. h2h_cu2sdpa.sh with gawk (Sol has no mawk). The checksums printed are compared with
# the workstation conversion: header lines 2-4 (m, block count, sizes), the b line, the entries.
set -u
C=/scratch/mpeet/pietools/reach_1130/cardal
D=/scratch/mpeet/pietools/reach_1130/tmp/2714052/cr_sol_hs3d_N1_Q
F=$C/q3d_N1.dat-s
echo "=== node $(hostname) job ${SLURM_JOB_ID} start $(date -Is)"
AWK=gawk /usr/bin/time -v -o $C/conv.time bash $C/h2h_cu2sdpa.sh $D $F || { echo "=== CONVERSION FAILED"; exit 2; }
grep -E "Elapsed|Maximum resident" $C/conv.time
ls -l $F
echo "lines $(wc -l < $F)"
echo "hdr   $(sed -n 2,4p $F | md5sum)"
echo "b     $(sed -n 5p $F | md5sum)"
echo "ent   $(tail -n +6 $F | md5sum)"
echo "=== done $(date -Is)"
