#!/bin/bash
# batch_chain20.sh: the direct dual control prototype on the wave twins (after chain 19)
REC="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130"
cd "$REC" || exit 1
while ps -ef | grep -v grep | grep -q "batch_chain19.sh"; do sleep 20; done
echo "batch_chain20 start $(date)" >> batch.log
for L in wav1r_hctrlDQ_light_ctl+wt wav1r_hctrlDQ_light_ctl wav1_hctrlDQ_light_ctl wav1_hctrlDQ_light_ctl+h2 wav2_hctrlDQ_light_ctl wav2_hctrl_light_ctl+yv; do
  echo "== $L $(date +%H:%M:%S)" >> batch.log
  bash "$REC/run_study.sh" "$L" 1500 20 >> batch.log 2>&1
done
echo "batch_chain20 end $(date)" >> batch.log
