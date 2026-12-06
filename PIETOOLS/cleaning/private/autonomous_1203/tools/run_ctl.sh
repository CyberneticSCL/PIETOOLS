#!/bin/bash
# run_ctl.sh: the soundness controls 80, 50, 77 in sequence (one MATLAB each), cap 1500 s, 30 GB.
A="C:/Users/mpeet/AppData/Local/Temp/claude/363c499c6332a503/af90e0a1-bcff-4e8d-9a24-9aa4c52491cc/scratchpad/auto1203"
for w in 80 50 77; do
  echo "$(date +%H:%M:%S) start ctl $w" >> "$A/logs/ctl.progress"
  "/c/Program Files/MATLAB/R2025b/bin/matlab.exe" -batch "cd('$A'); ctl('$w')" > "$A/logs/ctl_$w.out" 2>&1 &
  start=$(date +%s); sleep 10; peak=0
  while true; do
    el=$(( $(date +%s) - start ))
    mem=$(powershell -NoProfile -Command "\$p=Get-CimInstance Win32_Process -Filter \"Name='MATLAB.exe'\" | Where-Object { \$_.CommandLine -like \"*ctl('$w')*\" }; if (\$p) { [math]::Round((\$p | Measure-Object -Property WorkingSetSize -Sum).Sum/1GB,2) } else { -1 }")
    [ "$mem" = "-1" ] && break
    peak=$(awk "BEGIN{m=$peak; if ($mem>m) m=$mem; print m}")
    if [ "$el" -ge 1500 ] || awk "BEGIN{exit !($mem > 30)}"; then
      powershell -NoProfile -Command "Get-CimInstance Win32_Process -Filter \"Name='MATLAB.exe'\" | Where-Object { \$_.CommandLine -like \"*ctl('$w')*\" } | ForEach-Object { Stop-Process -Id \$_.ProcessId -Force }"
      echo "$(date +%H:%M:%S) ctl $w STOPPED (t=${el}s, ${mem} GB)" >> "$A/logs/ctl.progress"; break
    fi
    sleep 10
  done
  echo "$(date +%H:%M:%S) end ctl $w, peak ${peak} GB: $(grep -h '^CTL' $A/logs/ctl_$w.log 2>/dev/null)" >> "$A/logs/ctl.progress"
done
echo "$(date +%H:%M:%S) CTL DONE" >> "$A/logs/ctl.progress"
