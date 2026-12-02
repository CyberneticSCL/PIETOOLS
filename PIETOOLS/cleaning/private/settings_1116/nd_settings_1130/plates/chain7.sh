#!/bin/bash
# chain7.sh: one round of levers on the direct-form gain of the moment plate (after chain6): the pair cap at Jmax(T), a = 5, the lift raise, no face terms
P="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130/plates"
cd "$P" || exit 1
while ps -ef | grep -v grep | grep -q "chain6.sh"; do sleep 15; done
echo "chain7 start $(date)" >> chain.log
for L in mv_hinfQ_light_dD0+degQ011+cap0 mv_hinfQ_light_dD0+degQ011+a5 mv_hinfQ_light_degQ011 mv_hinfQ_light_dD0+degQ011+fnone; do
  echo "== $L $(date +%H:%M:%S)" >> chain.log
  bash "$P/run_plate.sh" "$L" 1200 20 >> chain.log 2>&1
done
echo "chain7 end $(date)" >> chain.log
