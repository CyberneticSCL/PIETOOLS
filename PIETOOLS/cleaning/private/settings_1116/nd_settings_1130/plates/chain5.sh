#!/bin/bash
# chain5.sh: the moment-velocity form of the hinged plate (after chain4 ends): stability 'Q' and 'P', gain 'Q' (a = 1, 2) and 'P', estimator, controller, open-loop gains of the synthesis plants
P="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130/plates"
cd "$P" || exit 1
while ps -ef | grep -v grep | grep -q "chain4.sh"; do sleep 20; done
echo "chain5 start $(date)" >> chain.log
for L in mv_stabQ_light_dD0+degQ011 mv_stabP_light mv_hinfQ_light_dD0+degQ011 mv_hinfQ_light_dD0+degQ011+a2 mv_hinfP_light mvobs_hest_light mvctl_hctrl_light mvobs_hinfQ_light_dD0+degQ011 mvctl_hinfQ_light_dD0+degQ011; do
  echo "== $L $(date +%H:%M:%S)" >> chain.log
  bash "$P/run_plate.sh" "$L" 1200 20 >> chain.log 2>&1
done
echo "chain5 end $(date)" >> chain.log
