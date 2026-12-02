#!/bin/bash
# run_ws.sh KIND MAXSEC: recert_run(KIND) in a MATLAB batch on the workstation; polls the
# working set every 10 s, stops after MAXSEC s or above 40 GB, prints the peak.
D="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/recert_1202"
cd "$D" || exit 1
K="$1"; MAXSEC="${2:-900}"
"/c/Program Files/MATLAB/R2025b/bin/matlab.exe" -batch "cd('$D'); recert_run('$K')" > "recert_${K}_stdout.log" 2>&1 &
start=$(date +%s); sleep 15; peak=0
while true; do
  el=$(( $(date +%s) - start ))
  mem=$(powershell -NoProfile -Command "\$p=Get-CimInstance Win32_Process -Filter \"Name='MATLAB.exe'\" | Where-Object { \$_.CommandLine -like '*recert_run*' }; if (\$p) { [math]::Round((\$p | Measure-Object -Property WorkingSetSize -Sum).Sum/1GB,2) } else { -1 }")
  if [ "$mem" = "-1" ]; then echo "MATLAB exited at t=${el}s"; break; fi
  peak=$(awk "BEGIN{m=$peak; if ($mem>m) m=$mem; print m}")
  if [ "$el" -ge "$MAXSEC" ] || awk "BEGIN{exit !($mem > 40)}"; then
    echo "STOP at t=${el}s mem=${mem}GB"
    powershell -NoProfile -Command "Get-CimInstance Win32_Process -Filter \"Name='MATLAB.exe'\" | Where-Object { \$_.CommandLine -like '*recert_run*' } | ForEach-Object { Stop-Process -Id \$_.ProcessId -Force }"
    break
  fi
  sleep 10
done
echo "peak working set ${peak} GB"
grep -E "^RECERT|^---|rror" "recert_${K}_diary.log" | cut -c1-260
