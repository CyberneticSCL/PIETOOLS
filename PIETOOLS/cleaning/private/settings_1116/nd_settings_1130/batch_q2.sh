#!/bin/bash
# batch_q2.sh: the 2-D twin of the wave in the direct ('Q') form: tiers, the take-away variants, x2 in H2
REC="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130"
cd "$REC" || exit 1
echo "batch_q2 start $(date)" >> batch.log
for L in wav2_stabQ_light wav2_stabQ_light_h2 wav2_stabQ_stripped wav2_stabQ_stripped_h2 wav2_stabQ_light_capm1 wav2_stabQ_light_h2+capm1 wav2_stabQ_light_fnone wav2_stabQ_light_h2+fnone wav2_stabQ_light_capm1+fnone wav2_stabQ_light_h2+capm1+fnone wav2_stabQ_light_h2+capm2 wav2_stabQ_light_h2+dD0+degQ011 wav2_stabQ_light_dD0 wav2_stabQ_light_degQ011 wav2_stabQ_heavy_h2; do
  echo "== $L $(date +%H:%M:%S)" >> batch.log
  bash "$REC/run_study.sh" "$L" 1500 20 >> batch.log 2>&1
done
echo "batch_q2 end $(date)" >> batch.log
