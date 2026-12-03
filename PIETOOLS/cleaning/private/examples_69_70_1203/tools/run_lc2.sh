#!/bin/bash
# run_lc.sh <tag> <maxsec> <maxGB>: lc_run('<tag>') in a MATLAB batch; polls the working set
# every 10 s; stops after <maxsec> s or above <maxGB> GB; prints the peak and the result lines.
TAG="$1"; MAXSEC="$2"; MAXGB="$3"; CF="$4"
D="C:/Users/mpeet/AppData/Local/Temp/claude/363c499c6332a503/af90e0a1-bcff-4e8d-9a24-9aa4c52491cc/scratchpad/c1541"
"/c/Program Files/MATLAB/R2025b/bin/matlab.exe" -batch "cd('$D'); lc_run('${TAG}','${CF}')" > "$D/stdout_${TAG}.log" 2>&1 &
start=$(date +%s); sleep 10; peak=0
while true; do
  el=$(( $(date +%s) - start ))
  mem=$(powershell -NoProfile -Command "\$p=Get-CimInstance Win32_Process -Filter \"Name='MATLAB.exe'\" | Where-Object { \$_.CommandLine -like \"*lc_run('${TAG}'*\" }; if (\$p) { [math]::Round((\$p | Measure-Object -Property WorkingSetSize -Sum).Sum/1GB,2) } else { -1 }")
  if [ "$mem" = "-1" ]; then echo "MATLAB exited at t=${el}s"; break; fi
  peak=$(awk "BEGIN{m=$peak; if ($mem>m) m=$mem; print m}")
  if [ "$el" -ge "$MAXSEC" ] || awk "BEGIN{exit !($mem > $MAXGB)}"; then
    echo "STOP at t=${el}s mem=${mem}GB"
    powershell -NoProfile -Command "Get-CimInstance Win32_Process -Filter \"Name='MATLAB.exe'\" | Where-Object { \$_.CommandLine -like \"*lc_run('${TAG}'*\" } | ForEach-Object { Stop-Process -Id \$_.ProcessId -Force }"
    break
  fi
  sleep 10
done
echo "peak working set ${peak} GB, elapsed $(( $(date +%s) - start )) s"
grep -E "^##### case|post_verify|^##### case|\[.*\] dw|LIBCHECK DONE|rror" "$D/diary_${TAG}.log" | grep -v "Warning: Function inv"
