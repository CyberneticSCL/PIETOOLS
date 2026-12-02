#!/bin/bash
# run_plate.sh <label> <maxsec> <maxGB>: plate_study('<label>') in a MATLAB
# batch; polls the working set every 15 s; stops at <maxsec> s or <maxGB> GB
# (a stopped run writes a STOPPED row); the peak goes to peaks.log.
LABEL="$1"; MAXSEC="${2:-1200}"; MAXGB="${3:-20}"
P="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130/plates"
cd "$P" || exit 1
"/c/Program Files/MATLAB/R2025b/bin/matlab.exe" -batch "addpath('$P'); plate_study('${LABEL}')" > "${LABEL}_stdout.log" 2>&1 &
start=$(date +%s)
sleep 15
peak=0
while true; do
  el=$(( $(date +%s) - start ))
  mem=$(powershell -NoProfile -Command "\$p=Get-CimInstance Win32_Process -Filter \"Name='MATLAB.exe'\" | Where-Object { \$_.CommandLine -like \"*plate_study('${LABEL}')*\" }; if (\$p) { [math]::Round((\$p | Measure-Object -Property WorkingSetSize -Sum).Sum/1GB,2) } else { -1 }")
  if [ "$mem" = "-1" ]; then echo "$LABEL: MATLAB exited at t=${el}s, peak ${peak} GB"; break; fi
  peak=$(awk "BEGIN{m=$peak; if ($mem>m) m=$mem; print m}")
  if [ "$el" -ge "$MAXSEC" ] || awk "BEGIN{exit !($mem > $MAXGB)}"; then
    sleep 3
    echo "$LABEL: STOP at t=${el}s mem=${mem}GB peak ${peak} GB"
    echo "$(date '+%Y-%m-%d %H:%M'),$LABEL,STOPPED,,,,,,,$el,,stopped at ${mem} GB after ${el} s (cap ${MAXSEC} s / ${MAXGB} GB)" >> results.csv
    for i in 1 2 3 4 5 6; do left=$(powershell -NoProfile -ExecutionPolicy Bypass -File "C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130/killml.ps1" "plate_study('${LABEL}')"); [ "$left" = "0" ] && break; sleep 5; done; echo "kill verified: $left left"
    break
  fi
  sleep 15
done
echo "$LABEL: peak working set ${peak} GB (t=${el}s)" >> peaks.log
grep -E "^ROW |^Size:|lpi_ineq: " "${LABEL}_diary.log" | tail -4
