#!/bin/bash
# chain13.sh (after chain12): the estimator with the shaped velocity sensor
# y = int 36*b*x2 and z = int x2 (light, with its raise).
P="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130/plates"
cd "$P" || exit 1
while ps -ef | grep -v grep | grep -qE "chain12.sh"; do sleep 15; done
echo "chain13 start $(date)" >> chain.log
for spec in "mvvobsb_hest_light 1800 30"; do
  set -- $spec
  echo "== $1 $(date +%H:%M:%S)" >> chain.log
  bash "$P/run_plate.sh" "$1" "$2" "$3" >> chain.log 2>&1
done
echo "chain13 end $(date)" >> chain.log
