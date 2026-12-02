#!/bin/bash
# batch1.sh: the first pass of the 3-D matrix, sequential, one MATLAB at a
# time: every plant at stripped and light, stability 'P' and (where the
# plant has w and z) the H-infinity gain 'P'. Caps per run: 3600 s, 40 GB.
REC="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130"
cd "$REC" || exit 1
echo "batch1 start $(date)" >> batch.log
for L in \
  ex74_stabP_stripped ex74_hinfP_stripped ex74_stabP_light ex74_hinfP_light \
  ex73_stabP_stripped ex73_hinfP_stripped ex73_stabP_light ex73_hinfP_light \
  ex75_hinfP_stripped ex75_hinfP_light \
  ex53_stabP_stripped ex53_stabP_light \
  ex55_stabP_stripped ex55_stabP_light \
  ex54_stabP_stripped ex54_stabP_light \
  ; do
  echo "== $L $(date '+%H:%M:%S')" >> batch.log
  bash "$REC/run_study.sh" "$L" 3600 40 >> batch.log 2>&1
done
echo "batch1 end $(date)" >> batch.log
