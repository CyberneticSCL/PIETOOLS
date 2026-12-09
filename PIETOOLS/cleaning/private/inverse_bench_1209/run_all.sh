#!/bin/zsh
# RUN_ALL.SH runs the inverse benchmark: for each case of IB_CASES, the
# synthesis (IB_SYNTH) and the gain recovery sweep (IB_GAIN), each in its
# own MATLAB process with a time cap, logging to results/log_<case>.txt and
# appending to results/gain.csv. A case whose syn_<case>.mat exists is not
# re-synthesized; a case whose gain_<case>.mat exists is skipped.
# DB, 12/09/2026: Initial coding.
HERE=${0:A:h}
ROOT=/Users/danilobraghini/Documents/GitHub/PIETOOLS/PIETOOLS
OUT=$HERE/results
MATLAB=/Applications/MATLAB_R2024b.app/bin/matlab
mkdir -p $OUT
CASES1=(demo6_ctrl demo5_est demo7_ctrl demo7_est ch5_pie3_ctrl ch5_pie3_est ch2_odepde ch6_dde_B3 \
        pde27_est pde28_est pde29_ctrl pde30_ctrl pde31_ctrl pde32_ctrl pde51_est pde52_ctrl \
        dde_B2_ctrl dde_ex3_ctrl dde_est1_12 dde_est2_12 dde_est3_12 dde_est2_10)
CASES2=(ch7_2d_est_int ch7_2d_est_L2 demo12_2d_ctrl pde48_2d_est pde78_2d_est pde79_2d_ctrl)
PRE="cd('$ROOT'); evalc('pietools_path_update'); cd('$HERE');"
run() { # run SECONDS CASE MATLABCMD
  perl $HERE/tcap.pl $1 $MATLAB -batch "$PRE $3" >> $OUT/log_$2.txt 2>&1
  local rc=$?
  [ $rc -ne 0 ] && echo "$(date +%T) $2: exit $rc (timeout or error)" | tee -a $OUT/progress.txt
}
echo "$(date) start" >> $OUT/progress.txt
for c in $CASES1 $CASES2; do
  if (( ${CASES2[(Ie)$c]} )); then TS=10800; TG=14400; else TS=3600; TG=5400; fi
  [ -f $OUT/syn_$c.mat ] || { echo "$(date +%T) $c: synthesis" >> $OUT/progress.txt; run $TS $c "ib_synth('$c','$OUT');"; }
  [ -f $OUT/gain_$c.mat ] || { echo "$(date +%T) $c: gain" >> $OUT/progress.txt; run $TG $c "ib_gain('$c','$OUT');"; }
done
echo "$(date) done" >> $OUT/progress.txt
