#!/bin/bash
# batch_chain12.sh: the new 2-D wave example through the library path, then the synthesis LPIs on the wave twins (was chain 10) and the H2 base-raise comparison (was chain 11); after chain 9 and the suite
REC="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130"
ROOT="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS"
cd "$REC" || exit 1
while ps -ef | grep -v grep | grep -qE "batch_chain[2-9].sh|batch_suite.sh"; do sleep 30; done
echo "batch_chain12 start $(date)" >> batch.log
echo "== libcheck 2-D wave example $(date +%H:%M:%S)" >> batch.log
"/c/Program Files/MATLAB/R2025b/bin/matlab.exe" -batch "run('$ROOT/pietools_path_update.m'); cd('$REC'); diary('libcheck_2dwave_diary.log'); libcheck_sol('lib2dwave_cases.csv','libcheck_2dwave.csv'); diary off" > libcheck_2dwave_stdout.log 2>&1
echo "== libcheck 2-D wave done $(date +%H:%M:%S): $(tail -2 libcheck_2dwave.csv | tr '\n' ' ')" >> batch.log
for L in wav1_hest_light_obs wav2_hest_light_obs wav1_hest_light_obs+h2 wav1_hctrl_light_ctl wav2_hctrl_light_ctl wav1_hctrl_light_ctl+h2 wav1_h2ndw_light wav1_h2ncdw_light wav2_h2ndw_light wav2_h2ncdw_light wav1_h2n_heavy wav1_h2n_light_degQ2; do
  echo "== $L $(date +%H:%M:%S)" >> batch.log
  bash "$REC/run_study.sh" "$L" 1200 20 >> batch.log 2>&1
done
echo "batch_chain12 end $(date)" >> batch.log
