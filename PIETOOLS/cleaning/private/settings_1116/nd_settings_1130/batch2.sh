#!/bin/bash
# batch2.sh: workstation measurements of the candidate 3-D entries and of the
# example settings, shortest first; caps 3600 s and 52 GB per run.
REC="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130"
cd "$REC" || exit 1
echo "batch2 start $(date)" >> batch.log
for L in \
  ex53_stabP_light_bt1 ex75_hinfP_light_bt1 \
  ex74_stabP_light_a2+cap2+lam0.25 ex74_stabP_light_a2+cap2 ex74_hinfP_light_a2+cap2+lam0.25 \
  ex73_stabP_stripped_mix ex54_stabP_light_bt1+dD0 ex54_stabP_light_bt1 ex54_stabP_light \
  ex73_stabP_light_mix ex73_hinfP_stripped_mix ex73_hinfP_light_mix \
  ; do
  echo "== $L $(date '+%H:%M:%S')" >> batch.log
  bash "$REC/run_study.sh" "$L" 3600 52 >> batch.log 2>&1
done
echo "batch2 end $(date)" >> batch.log
