#!/bin/bash
# batch_chain23.sh: the direct dual controller on the 2-D both-H2 weighted wave: Q degree 2, heavy, one raise
REC="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130"
cd "$REC" || exit 1
echo "batch_chain23 start $(date)" >> batch.log
for L in wav2_hctrlDQ_light_ctl+h2+wt+degQ2 wav2_hctrlDQ_heavy_ctl+h2+wt wav2_hctrlDQ_light_ctl+h2+wt+r1; do
  echo "== $L $(date +%H:%M:%S)" >> batch.log
  bash "$REC/run_study.sh" "$L" 2400 24 >> batch.log 2>&1
done
echo "batch_chain23 end $(date)" >> batch.log
