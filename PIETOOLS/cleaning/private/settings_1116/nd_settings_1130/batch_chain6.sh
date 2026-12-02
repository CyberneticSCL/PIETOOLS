#!/bin/bash
# batch_chain6.sh: the paper's construction as settings: the undamped (a00) and damped wave twins at deg_Q [0 1 1] (1-D [0 0 0]), no faces, dD 0 (after batch_chain5.sh ends)
REC="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130"
cd "$REC" || exit 1
while ps -ef | grep -v grep | grep -qE "batch_chain[2345]?.sh"; do sleep 30; done
echo "batch_chain6 start $(date)" >> batch.log
for L in wav1_stabQ_light_a00 wav1_stabQ_light_a00+degQ0+fnone+dD0 wav1_stabQ_light_a00+degQ0+fnone+dD0+capm1 wav2_stabQ_light_a00 wav2_stabQ_light_a00+degQ011+fnone+dD0 wav2_stabQ_light_a00+degQ011+fnone+dD0+cap0 wav2_stabQ_light_a00+degQ0+fnone+dD0 wav2_stabQ_light_degQ011+fnone+dD0+cap0 wav2_stabQ_light_a00+degQ011+fnone+dD0+cap0+h2; do
  echo "== $L $(date +%H:%M:%S)" >> batch.log
  bash "$REC/run_study.sh" "$L" 1500 20 >> batch.log 2>&1
done
echo "batch_chain6 end $(date)" >> batch.log
