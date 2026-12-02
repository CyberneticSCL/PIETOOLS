#!/bin/bash
# chain12.sh (after the mvvobs raise): pass-1 runs (no raise, mr0) of the
# synthesis LPIs on the plate, over the levers dD 0, the weight scaled to
# max 1 (b16), the stripped tier; the gain in the storage form 'P' on the
# moment output (example 77) and on the velocity output.
P="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130/plates"
cd "$P" || exit 1
while ps -ef | grep -v grep | grep -qE "run_plate.sh"; do sleep 15; done
echo "chain12 start $(date)" >> chain.log
for spec in "mvvctl_hctrl_light_mr0 900 30" "mvvobs_hest_light_dD0+mr0 900 30" "mvctl_hctrl_light_dD0+mr0 900 30" \
            "mvvobs_hest_light_b16+mr0 900 30" "mvvctl_hctrl_light_b16+mr0 900 30" "mvw_hinfP_light_mr0 900 30" \
            "mvv_hinfP_light_mr0 900 30" "mvvobs_hest_stripped_mr0 900 30" "mvvctl_hctrl_stripped_mr0 900 30"; do
  set -- $spec
  echo "== $1 $(date +%H:%M:%S)" >> chain.log
  bash "$P/run_plate.sh" "$1" "$2" "$3" >> chain.log 2>&1
done
echo "chain12 end $(date)" >> chain.log
