#!/bin/bash
# batch_chain13.sh: the 1-D damped wave in energy coordinates (x1 = u_s, x2 = u_t): stability in both forms, the gain, the estimator, the controller (after h2probe)
REC="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130"
cd "$REC" || exit 1
while ps -ef | grep -v grep | grep -q "h2probe"; do sleep 20; done
while powershell -NoProfile -Command "if (Get-CimInstance Win32_Process -Filter \"Name='MATLAB.exe'\" | Where-Object { \$_.CommandLine -like '*h2probe*' }) { exit 0 } else { exit 1 }"; do sleep 20; done
echo "batch_chain13 start $(date)" >> batch.log
for L in wav1e_stabP_light wav1e_stabQ_light wav1e_hinfP_light wav1e_hinfQ_light wav1e_hest_light_obs wav1e_hctrl_light_ctl; do
  echo "== $L $(date +%H:%M:%S)" >> batch.log
  bash "$REC/run_study.sh" "$L" 900 20 >> batch.log 2>&1
done
echo "batch_chain13 end $(date)" >> batch.log
