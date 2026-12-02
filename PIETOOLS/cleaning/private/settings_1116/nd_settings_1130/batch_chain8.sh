#!/bin/bash
# batch_chain8.sh: the H2 norm ('o', 'c') and the dual gain ('Qd') on the wave twins, before (side copies) and after the direct construction (after batch_chain7.sh ends)
REC="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130"
cd "$REC" || exit 1
while ps -ef | grep -v grep | grep -qE "batch_chain[234567]?.sh"; do sleep 30; done
echo "batch_chain8 start $(date)" >> batch.log
for L in wav1_h2nold_light wav2_h2nold_light wav2_h2nold_light_h2 wav1_h2ncold_light wav2_h2ncold_light wav1_hinfQdold_light wav2_hinfQdold_light wav2_hinfQdold_light_h2 wav1_h2n_light wav2_h2n_light wav2_h2n_light_h2 wav1_h2nc_light wav2_h2nc_light wav1_hinfQd_light wav2_hinfQd_light wav2_hinfQd_light_h2; do
  echo "== $L $(date +%H:%M:%S)" >> batch.log
  bash "$REC/run_study.sh" "$L" 1500 20 >> batch.log 2>&1
done
echo "batch_chain8 end $(date)" >> batch.log
