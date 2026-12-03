#!/bin/bash
#SBATCH --job-name=cardal_score
#SBATCH --account=grp_mpeet
#SBATCH --partition=public
#SBATCH --qos=public
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=40G
#SBATCH --time=00:50:00
#SBATCH --output=/scratch/mpeet/pietools/reach_1130/logs/%x_%j.out
# sol_cardal_score.slurm (reach study, Sol, 12/01/2026): scores the last CARDAL iterate (job
# 2819611) and cuADMM's X_opt (job 2714346) with one routine, h2h_eval: relres = ||At'x - b||_2 /
# ||b||_2 in cuADMM's coordinates, and the least eigenvalue of each PSD block. Both against the
# input files of 2714346, linked as tempdir/cr_h2h_q3d_N1, the folder h2h_import reads.
# At.txt (1.86e8 triplets) is parsed once per score: peak ~20 GB, ~15 min, 11 CHE/h.
set -u
R=/scratch/mpeet/pietools/reach_1130
C=$R/cardal
export TMP=$R/tmp/score_${SLURM_JOB_ID}
export TMPDIR=$TMP TEMP=$TMP
mkdir -p $TMP
ln -s $R/tmp/2714052/cr_sol_hs3d_N1_Q $TMP/cr_h2h_q3d_N1
echo "=== node $(hostname) job ${SLURM_JOB_ID} start $(date -Is)"
/usr/bin/time -v -o $C/score.time /packages/apps/matlab/r2025b/bin/matlab -nodisplay -nosplash \
    -singleCompThread -batch "addpath('$C/score'); d = fullfile(tempdir,'cr_h2h_q3d_N1'); \
    t = tic; h2h_import('cardal','q3d_N1','$C/cardal_q3d_N1.out'); toc(t), \
    x = load(fullfile(d,'X_opt.txt')); Q = h2h_eval(d,x); toc(t), \
    fprintf('H2H SCORE cuadmm q3d_N1: relres %.3g, worst min eig / max eig %.3g, trace %.4g\n', \
    Q.relres,Q.mineig_rel,Q.trace)"
rc=$?
grep -E "Elapsed|Maximum resident" $C/score.time
echo "=== matlab exit $rc $(date -Is)"
rm $TMP/cr_h2h_q3d_N1; rmdir $TMP
exit $rc
