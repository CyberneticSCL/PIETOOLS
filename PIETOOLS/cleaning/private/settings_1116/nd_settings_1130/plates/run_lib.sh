#!/bin/bash
# run_lib.sh <label> <casefile> <maxsec> <maxGB>: libcheck('<casefile>',
# '<label>.csv') through the library path (the example file, its flags and
# st, convert_PIETOOLS_PDE, PIETOOLS_auto_execute) in a MATLAB batch with
# diary <label>_diary.log; polls the working set every 15 s; stops at
# <maxsec> s or <maxGB> GB; the peak goes to peaks.log.
LABEL="$1"; CASES="$2"; MAXSEC="${3:-1200}"; MAXGB="${4:-20}"
P="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130/plates"
ROOT="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS"
cd "$P" || exit 1
"/c/Program Files/MATLAB/R2025b/bin/matlab.exe" -batch "cd('$ROOT'); pietools_path_update; addpath('$P'); diary('$P/${LABEL}_diary.log'); libcheck('$P/${CASES}','$P/${LABEL}.csv'); diary off" > "${LABEL}_stdout.log" 2>&1 &
start=$(date +%s)
sleep 15
peak=0
while true; do
  el=$(( $(date +%s) - start ))
  mem=$(powershell -NoProfile -Command "\$p=Get-CimInstance Win32_Process -Filter \"Name='MATLAB.exe'\" | Where-Object { \$_.CommandLine -like \"*${LABEL}.csv*\" }; if (\$p) { [math]::Round((\$p | Measure-Object -Property WorkingSetSize -Sum).Sum/1GB,2) } else { -1 }")
  if [ "$mem" = "-1" ]; then echo "$LABEL: MATLAB exited at t=${el}s, peak ${peak} GB"; break; fi
  peak=$(awk "BEGIN{m=$peak; if ($mem>m) m=$mem; print m}")
  if [ "$el" -ge "$MAXSEC" ] || awk "BEGIN{exit !($mem > $MAXGB)}"; then
    sleep 3
    echo "$LABEL: STOP at t=${el}s mem=${mem}GB peak ${peak} GB"
    echo "STOPPED,$LABEL,,,,,,,,,stopped at ${mem} GB after ${el} s (cap ${MAXSEC} s / ${MAXGB} GB)" >> "${LABEL}.csv"
    for i in 1 2 3 4 5 6; do left=$(powershell -NoProfile -ExecutionPolicy Bypass -File "C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130/killml.ps1" "${LABEL}.csv"); [ "$left" = "0" ] && break; sleep 5; done; echo "kill verified: $left left"
    break
  fi
  sleep 15
done
echo "$LABEL: peak working set ${peak} GB (t=${el}s)" >> peaks.log
cat "${LABEL}.csv"
