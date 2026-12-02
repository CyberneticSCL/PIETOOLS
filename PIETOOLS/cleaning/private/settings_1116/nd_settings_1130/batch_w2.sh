#!/bin/bash
# batch_w2.sh: the 2-D twin of the wave (wav2): tiers and the take-away variants
REC="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130"
cd "$REC" || exit 1
echo "batch_w2 start $(date)" >> batch.log
for L in wav2_stabP_stripped wav2_stabP_light wav2_stabP_stripped_capm1 wav2_stabP_stripped_capm2 wav2_stabP_stripped_dwf0 wav2_stabP_stripped_fnone wav2_stabP_stripped_dD0 wav2_stabP_light_dD0 wav2_stabP_light_capm1 wav2_stabP_stripped_capm1+c1+pall wav2_stabP_stripped_capm1+len3 wav2_stabP_stripped_capm1+a2 wav2_stabQ_light wav2_stabQ_stripped wav2_stabP_heavy wav2_stabP_light_bt1 wav2_stabP_stripped_capm1+dD2; do
  echo "== $L $(date +%H:%M:%S)" >> batch.log
  bash "$REC/run_study.sh" "$L" 1500 20 >> batch.log 2>&1
done
echo "batch_w2 end $(date)" >> batch.log
