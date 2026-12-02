#!/bin/bash
# chain6.sh: the moment-velocity form, direct form only (the 'P' runs dropped at the maintainer's instruction): gain 'Q' (a = 1, 2), estimator and controller once, open-loop gains of the synthesis plants
P="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130/plates"
cd "$P" || exit 1
echo "chain6 start $(date)" >> chain.log
for L in mv_hinfQ_light_dD0+degQ011 mv_hinfQ_light_dD0+degQ011+a2 mvobs_hest_light mvctl_hctrl_light mvobs_hinfQ_light_dD0+degQ011 mvctl_hinfQ_light_dD0+degQ011; do
  echo "== $L $(date +%H:%M:%S)" >> chain.log
  bash "$P/run_plate.sh" "$L" 1200 20 >> chain.log 2>&1
done
echo "chain6 end $(date)" >> chain.log
