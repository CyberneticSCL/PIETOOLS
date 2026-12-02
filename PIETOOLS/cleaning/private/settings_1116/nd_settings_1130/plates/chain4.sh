#!/bin/bash
# chain4.sh: the clamped plate of the library (alp0 = 0.2), direct form at light, epneg 0 (60-minute, 30 GB cap)
P="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130/plates"
cd "$P" || exit 1
echo "chain4 start $(date)" >> chain.log
for L in cl_stabQ_light; do
  echo "== $L $(date +%H:%M:%S)" >> chain.log
  bash "$P/run_plate.sh" "$L" 3600 30 >> chain.log 2>&1
done
echo "chain4 end $(date)" >> chain.log
