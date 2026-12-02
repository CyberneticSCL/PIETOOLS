#!/bin/bash
# run_eta_7475.sh: eta_7475 in a MATLAB batch; polls the working set of its
# MATLAB process every 10 s, stops it after 1200 s or above 40 GB, prints the peak.
D="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130"
cd "$D" || exit 1
rm -f eta_7475_diary.log eta_7475_stdout.log
"/c/Program Files/MATLAB/R2025b/bin/matlab.exe" -batch "cd('$D'); eta_7475" > eta_7475_stdout.log 2>&1 &
start=$(date +%s); sleep 15; peak=0
while true; do
  el=$(( $(date +%s) - start ))
  mem=$(powershell -NoProfile -Command "\$p=Get-CimInstance Win32_Process -Filter \"Name='MATLAB.exe'\" | Where-Object { \$_.CommandLine -like '*eta_7475*' }; if (\$p) { [math]::Round((\$p | Measure-Object -Property WorkingSetSize -Sum).Sum/1GB,2) } else { -1 }")
  echo "$(date +%H:%M:%S) t=${el}s mem=${mem}GB"
  if [ "$mem" = "-1" ]; then echo "MATLAB exited at t=${el}s"; break; fi
  peak=$(awk "BEGIN{m=$peak; if ($mem>m) m=$mem; print m}")
  if [ "$el" -ge 1200 ] || awk "BEGIN{exit !($mem > 40)}"; then
    echo "STOP at t=${el}s mem=${mem}GB"
    powershell -NoProfile -Command "Get-CimInstance Win32_Process -Filter \"Name='MATLAB.exe'\" | Where-Object { \$_.CommandLine -like '*eta_7475*' } | ForEach-Object { Stop-Process -Id \$_.ProcessId -Force }"
    break
  fi
  sleep 10
done
echo "peak working set ${peak} GB"
grep -E "^ETA|##### case|error" eta_7475_diary.log
