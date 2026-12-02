#!/bin/bash
# chain10.sh (after chain9): the gain in the storage form 'P' on the plant of
# example 77 (the L = 0 instance of the estimator LPI).
P="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130/plates"
cd "$P" || exit 1
while ps -ef | grep -v grep | grep -qE "chain9.sh"; do sleep 15; done
echo "chain10 start $(date)" >> chain.log
for spec in "mvw_hinfP_light 1800 25"; do
  set -- $spec
  echo "== $1 $(date +%H:%M:%S)" >> chain.log
  bash "$P/run_plate.sh" "$1" "$2" "$3" >> chain.log 2>&1
done
echo "chain10 end $(date)" >> chain.log
