#!/bin/bash
# chain3.sh: the moment-velocity form of the hinged plate (stability 'Q' and 'P', gain 'Q', estimator, controller), then the clamped plate probe (after chain2 ends)
P="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130/plates"
cd "$P" || exit 1
while ps -ef | grep -v grep | grep -q "chain2.sh"; do sleep 20; done
echo "chain3 start $(date)" >> chain.log
for L in mv_stabQ_light_dD0+degQ011 mv_stabP_light mv_hinfQ_light_dD0+degQ011 mvobs_hest_light mvctl_hctrl_light cl_stabQ_light_degQ033+cap0+fnone; do
  echo "== $L $(date +%H:%M:%S)" >> chain.log
  bash "$P/run_plate.sh" "$L" 1200 20 >> chain.log 2>&1
done
echo "chain3 end $(date)" >> chain.log
