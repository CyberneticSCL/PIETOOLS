#!/bin/bash
# chain13b.sh (after chain12; replaces chain13, chain14): the weight scaled to
# max 1 (b16: pass 1 of the estimator and the controller closer to the
# reference than at the unscaled weight); the estimator with the shaped
# velocity sensor y = int 36*b*x2, z = int x2, and the controller on
# z = [int x2; u], each at light with its raise.
P="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130/plates"
cd "$P" || exit 1
while ps -ef | grep -v grep | grep -qE "chain12.sh"; do sleep 15; done
echo "chain13b start $(date)" >> chain.log
for spec in "mvvobsb_hest_light_b16 1800 30" "mvvctl_hctrl_light_b16 1800 30"; do
  set -- $spec
  echo "== $1 $(date +%H:%M:%S)" >> chain.log
  bash "$P/run_plate.sh" "$1" "$2" "$3" >> chain.log 2>&1
done
echo "chain13b end $(date)" >> chain.log
