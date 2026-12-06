#!/bin/bash
# run_rc77.sh: rc77(0.2230739) in a MATLAB batch; polls the working set every 10 s; stops after 1140 s or above 40 GB.
D="C:/Users/mpeet/AppData/Local/Temp/claude/363c499c6332a503/af90e0a1-bcff-4e8d-9a24-9aa4c52491cc/scratchpad/c1541"
"/c/Program Files/MATLAB/R2025b/bin/matlab.exe" -batch "cd('$D'); rc77(0.2230739)" > "$D/stdout_rc77.log" 2>&1 &
start=$(date +%s); sleep 10; peak=0
while true; do
  el=$(( $(date +%s) - start ))
  mem=$(powershell -NoProfile -Command "\$p=Get-CimInstance Win32_Process -Filter \"Name='MATLAB.exe'\" | Where-Object { \$_.CommandLine -like '*rc77*' }; if (\$p) { [math]::Round((\$p | Measure-Object -Property WorkingSetSize -Sum).Sum/1GB,2) } else { -1 }")
  if [ "$mem" = "-1" ]; then echo "MATLAB exited at t=${el}s"; break; fi
  peak=$(awk "BEGIN{m=$peak; if ($mem>m) m=$mem; print m}")
  if [ "$el" -ge 1140 ] || awk "BEGIN{exit !($mem > 40)}"; then
    echo "STOP at t=${el}s mem=${mem}GB"
    powershell -NoProfile -Command "Get-CimInstance Win32_Process -Filter \"Name='MATLAB.exe'\" | Where-Object { \$_.CommandLine -like '*rc77*' } | ForEach-Object { Stop-Process -Id \$_.ProcessId -Force }"
    break
  fi
  sleep 10
done
echo "peak working set ${peak} GB, elapsed $(( $(date +%s) - start )) s"
grep -E "^## |^--- rc77|^RC77|\[Hinf_gain|rror" "$D/diary_rc77.log" | grep -v "Warning: Function inv"
