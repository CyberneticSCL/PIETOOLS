#!/bin/zsh
# RUN_SEP.SH the separable-P study: each 1-D case synthesized with the
# Lyapunov operator restricted to R1 = R2 (IB_SYNTH variant 'sep'), then the
# gain recovered by the separable inverse ('inv', routed automatically) and
# 'qp' (IB_GAIN), into results_sep/.
# DB, 12/09/2026: Initial coding.
# DB, 12/13/2026: config inv_gk dropped (opts.inv1d removed from @opvar/inv).
HERE=${0:A:h}
ROOT=/Users/danilobraghini/Documents/GitHub/PIETOOLS/PIETOOLS
OUT=$HERE/results_sep
MATLAB=/Applications/MATLAB_R2024b.app/bin/matlab
mkdir -p $OUT
CASES1=(demo6_ctrl demo5_est demo7_ctrl demo7_est ch5_pie3_ctrl ch5_pie3_est ch2_odepde ch6_dde_B3 \
        pde27_est pde28_est pde29_ctrl pde30_ctrl pde31_ctrl pde32_ctrl pde51_est pde52_ctrl \
        dde_B2_ctrl dde_ex3_ctrl dde_est1_12 dde_est2_12 dde_est3_12 dde_est2_10)
PRE="cd('$ROOT'); evalc('pietools_path_update'); cd('$HERE');"
CFG="{'inv','inv_d8','qp_default','qp_auto','qp_leg8_cont','qp_leg10_cont'}"
echo "$(date) start" >> $OUT/progress.txt
for c in $CASES1; do
  echo "$(date +%T) $c: synthesis" >> $OUT/progress.txt
  perl $HERE/tcap.pl 3600 $MATLAB -batch "$PRE ib_synth('$c','$OUT','sep');" >> $OUT/log_$c.txt 2>&1
  echo "$(date +%T) $c: gain" >> $OUT/progress.txt
  perl $HERE/tcap.pl 1800 $MATLAB -batch "$PRE ib_gain('$c','$OUT',$CFG);" >> $OUT/log_$c.txt 2>&1
done
echo "$(date) done" >> $OUT/progress.txt
