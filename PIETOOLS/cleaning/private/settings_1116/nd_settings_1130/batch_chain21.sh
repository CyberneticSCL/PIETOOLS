#!/bin/bash
# batch_chain21.sh: the stability dual direct form on the wave twins (after chain 20)
REC="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130"
cd "$REC" || exit 1
while ps -ef | grep -v grep | grep -q "batch_chain20.sh"; do sleep 20; done
echo "batch_chain21 start $(date)" >> batch.log
for L in wav1_stabQd_light wav2_stabQd_light wav2_stabQd_light_h2 wav1r_stabQd_light; do
  echo "== $L $(date +%H:%M:%S)" >> batch.log
  bash "$REC/run_study.sh" "$L" 1200 20 >> batch.log 2>&1
done
echo "batch_chain21 end $(date)" >> batch.log
