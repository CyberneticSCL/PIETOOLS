#!/bin/bash
# batch_chain4.sh: the 2-D twin at the 3-D configuration of the direct form (cap 0, term set 'auto') (after batch_chain3.sh ends)
REC="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130"
cd "$REC" || exit 1
while ps -ef | grep -v grep | grep -qE "batch_chain.sh|batch_chain2.sh|batch_chain3.sh"; do sleep 30; done
echo "batch_chain4 start $(date)" >> batch.log
for L in wav2_stabQ_light_fa wav2_stabQ_light_cap0+fa wav2_stabQ_light_h2+cap0+fa wav2_stabQ_light_h2+cap0+f1; do
  echo "== $L $(date +%H:%M:%S)" >> batch.log
  bash "$REC/run_study.sh" "$L" 1500 20 >> batch.log 2>&1
done
echo "batch_chain4 end $(date)" >> batch.log
