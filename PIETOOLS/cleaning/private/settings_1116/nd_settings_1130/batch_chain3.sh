#!/bin/bash
# batch_chain3.sh: the 2-D twin in the direct form with the 3-D cap (cap 0), the faces one weight down (f1), no cap (after batch_chain2.sh ends)
REC="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130"
cd "$REC" || exit 1
while ps -ef | grep -v grep | grep -qE "batch_chain.sh|batch_chain2.sh"; do sleep 30; done
echo "batch_chain3 start $(date)" >> batch.log
for L in wav2_stabQ_light_cap0 wav2_stabQ_light_cap0+f1 wav2_stabQ_light_f1 wav2_stabQ_light_capn wav2_stabQ_light_h2+cap0 wav1_stabQ_light_cap0 wav1_stabQ_light_capn; do
  echo "== $L $(date +%H:%M:%S)" >> batch.log
  bash "$REC/run_study.sh" "$L" 1500 20 >> batch.log 2>&1
done
echo "batch_chain3 end $(date)" >> batch.log
