#!/bin/bash
# chain1.sh: the stability test, direct form, on the two formulations of the hinged damped plate
P="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130/plates"
cd "$P" || exit 1
echo "chain1 start $(date)" >> chain.log
for L in hL2_stabQ_light_dD0+degQ011 hH4_stabQ_light_dD0+degQ011; do
  echo "== $L $(date +%H:%M:%S)" >> chain.log
  bash "$P/run_plate.sh" "$L" 1200 20 >> chain.log 2>&1
done
echo "chain1 end $(date)" >> chain.log
