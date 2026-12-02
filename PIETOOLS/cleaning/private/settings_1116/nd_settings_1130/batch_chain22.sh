#!/bin/bash
# batch_chain22.sh: the direct dual control prototype and the coercive control on the 2-D twin, both states in H2, w(t) and u(t) weighted (after chain 21)
REC="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130"
cd "$REC" || exit 1
while ps -ef | grep -v grep | grep -q "batch_chain21.sh"; do sleep 20; done
echo "batch_chain22 start $(date)" >> batch.log
for L in wav1_hctrlDQ_light_ctl+h2+wt wav2_hctrlDQ_light_ctl+h2+wt wav2_hctrl_light_ctl+h2+wt wav2_hinfQ_light_ctl+h2+wt; do
  echo "== $L $(date +%H:%M:%S)" >> batch.log
  bash "$REC/run_study.sh" "$L" 1800 24 >> batch.log 2>&1
done
echo "batch_chain22 end $(date)" >> batch.log
