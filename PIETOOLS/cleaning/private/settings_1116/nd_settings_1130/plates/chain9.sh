#!/bin/bash
# chain9.sh (12/01 06:45): the estimator on y = int x2 with the weighted w(t);
# the open-loop gain in the dual form 'Pd' on the controller plant (does the
# dual storage certify the plate at light?); the controller rerun at 60 min.
P="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130/plates"
cd "$P" || exit 1
echo "chain9 start $(date)" >> chain.log
for spec in "mvobs2_hest_light 1800 30" "mvctl_hinfPd_light 1200 25" "mvctl_hctrl_light_r60 3600 30"; do
  set -- $spec
  echo "== $1 $(date +%H:%M:%S)" >> chain.log
  bash "$P/run_plate.sh" "$1" "$2" "$3" >> chain.log 2>&1
done
echo "chain9 end $(date)" >> chain.log
