#!/bin/bash
# chain14.sh (after chain13): the controller on the velocity output
# z = [int x2; u] (light, with its raise).
P="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130/plates"
cd "$P" || exit 1
while ps -ef | grep -v grep | grep -qE "chain1[23].sh"; do sleep 15; done
echo "chain14 start $(date)" >> chain.log
for spec in "mvvctl_hctrl_light 1800 30"; do
  set -- $spec
  echo "== $1 $(date +%H:%M:%S)" >> chain.log
  bash "$P/run_plate.sh" "$1" "$2" "$3" >> chain.log 2>&1
done
echo "chain14 end $(date)" >> chain.log
