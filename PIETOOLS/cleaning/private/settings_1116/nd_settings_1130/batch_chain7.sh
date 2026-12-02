#!/bin/bash
# batch_chain7.sh: the wave twins' gains with the gain executive of the tree (direct form since 12/01) (after batch_chain6.sh ends)
REC="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130"
cd "$REC" || exit 1
while ps -ef | grep -v grep | grep -qE "batch_chain[23456]?.sh"; do sleep 30; done
echo "batch_chain7 start $(date)" >> batch.log
for L in wav1_hinfQ_light_tree wav2_hinfQ_light_tree wav2_hinfQ_light_h2+tree wav2_hinfQ_light_cap0+f1+tree wav2_hinfQ_light_fnone+dD0+tree wav1_hinfQ_heavy_tree; do
  echo "== $L $(date +%H:%M:%S)" >> batch.log
  bash "$REC/run_study.sh" "$L" 1500 20 >> batch.log 2>&1
done
echo "batch_chain7 end $(date)" >> batch.log
