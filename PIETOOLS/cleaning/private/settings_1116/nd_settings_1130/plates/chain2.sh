#!/bin/bash
# chain2.sh: the stability candidate at cubic Q kernels with the size levers, then the two synthesis executives once at light
P="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130/plates"
cd "$P" || exit 1
echo "chain2 start $(date)" >> chain.log
for L in hL2_stabQ_light_dD0+degQ033+cap0+fnone hobs_hest_light hctl_hctrl_light; do
  echo "== $L $(date +%H:%M:%S)" >> chain.log
  bash "$P/run_plate.sh" "$L" 1200 20 >> chain.log 2>&1
done
echo "chain2 end $(date)" >> chain.log
