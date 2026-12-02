#!/bin/bash
# chain8.sh (after chain7): the estimator on the noise-free measurement (D21 = 0), the check of the bound 1
P="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130/plates"
cd "$P" || exit 1
while ps -ef | grep -v grep | grep -qE "chain[67].sh"; do sleep 15; done
echo "chain8 start $(date)" >> chain.log
for L in mvobs_hest_light_nonoise; do
  echo "== $L $(date +%H:%M:%S)" >> chain.log
  bash "$P/run_plate.sh" "$L" 1200 20 >> chain.log 2>&1
done
echo "chain8 end $(date)" >> chain.log
