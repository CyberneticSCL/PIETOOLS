#!/bin/bash
# run_nd.sh <function> <label> <maxsec> <maxGB>: runs <function>('<label>') in a MATLAB
# batch from nd56/tools; polls the working set of that MATLAB every 10 s; stops it after
# <maxsec> s or above <maxGB> GB; prints the peak and the RESULT/ERROR lines. 12/04/2026.
FN="$1"; LABEL="$2"; MAXSEC="$3"; MAXGB="$4"
D="C:/Users/mpeet/AppData/Local/Temp/claude/363c499c6332a503/af90e0a1-bcff-4e8d-9a24-9aa4c52491cc/scratchpad/nd56"
"/c/Program Files/MATLAB/R2025b/bin/matlab.exe" -batch "cd('$D/tools'); ${FN}('${LABEL}')" > "$D/logs/${LABEL}_stdout.log" 2>&1 &
start=$(date +%s); peak=0; sleep 10
while true; do
  el=$(( $(date +%s) - start ))
  mem=$(powershell -NoProfile -Command "\$p=Get-CimInstance Win32_Process -Filter \"Name='MATLAB.exe'\" | Where-Object { \$_.CommandLine -like \"*${FN}('${LABEL}')*\" }; if (\$p) { [math]::Round((\$p | Measure-Object -Property WorkingSetSize -Sum).Sum/1GB,2) } else { -1 }")
  if [ "$mem" = "-1" ]; then echo "MATLAB exited at t=${el}s"; break; fi
  peak=$(awk "BEGIN{m=$peak; if ($mem>m) m=$mem; print m}")
  if [ "$el" -ge "$MAXSEC" ] || awk "BEGIN{exit !($mem > $MAXGB)}"; then
    echo "STOP at t=${el}s mem=${mem}GB"
    powershell -NoProfile -Command "Get-CimInstance Win32_Process -Filter \"Name='MATLAB.exe'\" | Where-Object { \$_.CommandLine -like \"*${FN}('${LABEL}')*\" } | ForEach-Object { Stop-Process -Id \$_.ProcessId -Force }"
    break
  fi
  sleep 10
done
echo "peak working set ${peak} GB, elapsed $(( $(date +%s) - start )) s"
grep -E "^(RESULT|nv |##|SYM|CHK)|rror" "$D/logs/${LABEL}_diary.log" 2>/dev/null | grep -v "Name is nonexistent"
