#!/bin/bash
# batch_chain5.sh: the gain of the wave twins with the direct-form candidate of the gain executive (after batch_chain4.sh ends)
REC="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130"
cd "$REC" || exit 1
while ps -ef | grep -v grep | grep -qE "batch_chain.sh|batch_chain2.sh|batch_chain3.sh|batch_chain4.sh"; do sleep 30; done
echo "batch_chain5 start $(date)" >> batch.log
for L in wav1_hinfDQ_light wav2_hinfDQ_light wav2_hinfDQ_light_h2 wav2_hinfDQ_light_dD0 wav2_hinfDQ_light_fnone wav2_hinfDQ_light_cap0+f1 wav2_hinfDQ_light_cap0+f1+dD0; do
  echo "== $L $(date +%H:%M:%S)" >> batch.log
  bash "$REC/run_study.sh" "$L" 1500 20 >> batch.log 2>&1
done
echo "batch_chain5 end $(date)" >> batch.log
