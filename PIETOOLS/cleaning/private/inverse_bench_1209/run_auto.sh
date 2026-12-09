#!/bin/zsh
# RUN_AUTO.SH the follow-up of RUN_ALL.SH: for each synthesized case, the new
# default 'qp' (adaptive degree) and the old one (IB_GAIN, results/gain_auto.csv),
# and for the 1-D cases with an 'inv'-supported P the constant-R0 test
# (IB_CONSTR0, results/constR0.csv). One MATLAB process per case, time-capped.
# DB, 12/09/2026: Initial coding.
HERE=${0:A:h}
ROOT=/Users/danilobraghini/Documents/GitHub/PIETOOLS/PIETOOLS
OUT=$HERE/results
MATLAB=/Applications/MATLAB_R2024b.app/bin/matlab
CASES1=(demo6_ctrl demo5_est demo7_ctrl demo7_est ch5_pie3_ctrl ch5_pie3_est ch2_odepde ch6_dde_B3 \
        pde27_est pde28_est pde29_ctrl pde30_ctrl pde31_ctrl pde32_ctrl pde51_est pde52_ctrl \
        dde_B2_ctrl dde_ex3_ctrl dde_est1_12 dde_est2_12 dde_est3_12 dde_est2_10)
CASES2=(ch7_2d_est_int ch7_2d_est_L2 demo12_2d_ctrl pde48_2d_est pde78_2d_est pde79_2d_ctrl)
PRE="cd('$ROOT'); evalc('pietools_path_update'); cd('$HERE');"
echo "$(date) start" >> $OUT/progress_auto.txt
for c in $CASES1 $CASES2; do
  echo "$(date +%T) $c" >> $OUT/progress_auto.txt
  perl $HERE/tcap.pl 1800 $MATLAB -batch "$PRE ib_gain('$c','$OUT',{'qp_default','qp_auto'},'gain_auto.csv');" >> $OUT/logauto_$c.txt 2>&1
  if (( ${CASES1[(Ie)$c]} )) && [[ $c != pde31_ctrl && $c != pde32_ctrl ]]; then
    perl $HERE/tcap.pl 1800 $MATLAB -batch "$PRE ib_constR0('$c','$OUT');" >> $OUT/logauto_$c.txt 2>&1
  fi
done
echo "$(date) done" >> $OUT/progress_auto.txt
