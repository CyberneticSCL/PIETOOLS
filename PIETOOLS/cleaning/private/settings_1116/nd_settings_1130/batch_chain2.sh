#!/bin/bash
# batch_chain2.sh: the wave twins in the direct form with lower Q degrees (after batch_chain.sh ends)
REC="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130"
cd "$REC" || exit 1
while ps -ef | grep -v grep | grep -q "batch_chain.sh"; do sleep 30; done
echo "batch_chain2 start $(date)" >> batch.log
for L in wav2_stabQ_light_degQ0 wav2_stabQ_light_degQ0+capm1 wav2_stabQ_light_degQ100 wav2_stabQ_light_h2+degQ0 wav2_stabQ_light_h2+degQ0+capm1 wav1_stabQ_light_degQ0 wav1_stabQ_light_degQ0+capm1 wav1_stabQ_light_degQ100 wav1_stabQ_light_h2+degQ0; do
  echo "== $L $(date +%H:%M:%S)" >> batch.log
  bash "$REC/run_study.sh" "$L" 1500 20 >> batch.log 2>&1
done
echo "batch_chain2 end $(date)" >> batch.log
