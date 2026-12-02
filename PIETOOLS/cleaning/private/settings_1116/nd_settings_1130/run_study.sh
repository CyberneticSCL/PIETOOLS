#!/bin/bash
# run_study.sh <label> <maxsec> <maxGB>
# Runs study3d('<label>') in a MATLAB batch from this folder under a slot
# lock; polls the working set of the MATLAB process of this label every
# 15 s; stops the run after <maxsec> s or above <maxGB> GB (a stopped run
# writes no row to results.csv; the diary holds what it printed).
LABEL="$1"; MAXSEC="${2:-3600}"; MAXGB="${3:-40}"
REC="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130"
SLOT="C:/Users/mpeet/AppData/Local/Temp/claude/363c499c6332a503/af90e0a1-bcff-4e8d-9a24-9aa4c52491cc/scratchpad/matlab_slots/af90_study_${LABEL}.lock"
echo "$(date) study3d $LABEL" > "$SLOT"
cd "$REC" || exit 1
"/c/Program Files/MATLAB/R2025b/bin/matlab.exe" -batch "study3d('${LABEL}')" > "${LABEL}_stdout.log" 2>&1 &
start=$(date +%s)
sleep 15
peak=0
while true; do
  el=$(( $(date +%s) - start ))
  mem=$(powershell -NoProfile -Command "\$p=Get-CimInstance Win32_Process -Filter \"Name='MATLAB.exe'\" | Where-Object { \$_.CommandLine -like \"*study3d('${LABEL}')*\" }; if (\$p) { [math]::Round((\$p | Measure-Object -Property WorkingSetSize -Sum).Sum/1GB,2) } else { -1 }")
  if [ "$mem" = "-1" ]; then echo "$LABEL: MATLAB exited at t=${el}s, peak ${peak} GB"; break; fi
  peak=$(awk "BEGIN{m=$peak; if ($mem>m) m=$mem; print m}")
  if [ "$el" -ge "$MAXSEC" ] || awk "BEGIN{exit !($mem > $MAXGB)}"; then
    sleep 3
    echo "$LABEL: STOP at t=${el}s mem=${mem}GB peak ${peak} GB"
    echo "$(date '+%Y-%m-%d %H:%M'),$LABEL,,,,STOPPED,0,,,,,,,,$el,,stopped at ${mem} GB after ${el} s (cap ${MAXSEC} s / ${MAXGB} GB)" >> results.csv
    for i in 1 2 3 4 5 6; do left=$(powershell -NoProfile -ExecutionPolicy Bypass -File "C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130/killml.ps1" "study3d('${LABEL}')"); [ "$left" = "0" ] && break; sleep 5; done; echo "kill verified: $left left"
    break
  fi
  sleep 15
done
rm -f "$SLOT"
echo "$LABEL: peak working set ${peak} GB" >> peaks.log
grep -E "^ROW |lpi_ineq: |^Size:" "${LABEL}_diary.log" | tail -4
