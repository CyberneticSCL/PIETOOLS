#!/bin/bash
# batch3.sh: the rest of the workstation measurements after the transport
# cap-2 cases were cut (5M variables, beyond the hour cap): the all-Dirichlet
# candidates, the direct-form transport, the synthesis timings, the direct
# form of example 53; caps 3600 s and 52 GB.
REC="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130"
cd "$REC" || exit 1
echo "batch3 start $(date)" >> batch.log
for L in \
  ex74_stabQ_light_lam0.25 ex54_stabP_light_bt1+dD0 ex54_stabP_light_bt1 ex54_stabP_light \
  ex75_hest_stripped ex75_hest_light ctrl_hctrl_stripped ex53_stabQ_light ex73_stabP_light_mix \
  ; do
  echo "== $L $(date '+%H:%M:%S')" >> batch.log
  bash "$REC/run_study.sh" "$L" 3600 52 >> batch.log 2>&1
done
echo "batch3 end $(date)" >> batch.log
