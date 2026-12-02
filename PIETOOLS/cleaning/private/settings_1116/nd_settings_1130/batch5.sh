#!/bin/bash
# batch5.sh: wave candidates on the workstation beside the maintainer MATLAB (28 GB cap)
REC="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130"
cd "$REC" || exit 1
echo "batch5 start $(date)" >> batch.log
for L in wave2_stabQ_light_dD0+degQ011 ex73_stabP_stripped_capm1 wave2_stabQ_stripped_dD0+degQ011 wave2_stabP_stripped wave2_stabQ_light_dD0; do
  echo "== $L $(date +%H:%M:%S)" >> batch.log
  bash "$REC/run_study.sh" "$L" 3600 28 >> batch.log 2>&1
done
echo "batch5 end $(date)" >> batch.log
