#!/bin/bash
# run_pdn.sh <label> <maxsec> <maxGB> [function]: runs <function>('<label>')
# (default pdn_run; diary logs/n_<label>_diary.log) in a MATLAB batch; polls the working set of the MATLAB
# processes of this run every 10 s; stops the run after <maxsec> s or above
# <maxGB> GB; prints the peak working set and the diary. 12/03/2026.
LABEL="$1"; MAXSEC="$2"; MAXGB="$3"; FN="${4:-pdn_run}"
D="C:/Users/mpeet/AppData/Local/Temp/claude/363c499c6332a503/af90e0a1-bcff-4e8d-9a24-9aa4c52491cc/scratchpad/platedj"
mkdir -p "$D/logs"
rm -f "$D/logs/n_${LABEL}_diary.log" "$D/logs/n_${LABEL}_stdout.log"
"/c/Program Files/MATLAB/R2025b/bin/matlab.exe" -batch "cd('$D/tools'); ${FN}('${LABEL}')" > "$D/logs/n_${LABEL}_stdout.log" 2>&1 &
start=$(date +%s)
sleep 10
peak=0
while true; do
  el=$(( $(date +%s) - start ))
  mem=$(powershell -NoProfile -Command "\$p=Get-CimInstance Win32_Process -Filter \"Name='MATLAB.exe'\" | Where-Object { \$_.CommandLine -like \"*${FN}('${LABEL}')*\" }; if (\$p) { [math]::Round((\$p | Measure-Object -Property WorkingSetSize -Sum).Sum/1GB,2) } else { -1 }")
  if [ "$mem" = "-1" ]; then echo "MATLAB exited at t=${el}s"; break; fi
  peak=$(awk "BEGIN{m=$peak; if ($mem>m) m=$mem; print m}")
  if [ $((el % 60)) -lt 10 ]; then echo "t=${el}s mem=${mem}GB"; fi
  if [ "$el" -ge "$MAXSEC" ] || awk "BEGIN{exit !($mem > $MAXGB)}"; then
    echo "STOP at t=${el}s mem=${mem}GB"
    powershell -NoProfile -Command "Get-CimInstance Win32_Process -Filter \"Name='MATLAB.exe'\" | Where-Object { \$_.CommandLine -like \"*${FN}('${LABEL}')*\" } | ForEach-Object { Stop-Process -Id \$_.ProcessId -Force }"
    break
  fi
  sleep 10
done
echo "peak working set ${peak} GB, elapsed $(( $(date +%s) - start )) s"
echo "===== diary"
grep -v -E "Name is nonexistent or not a directory|^Toolbox .* added to the Matlab path" "$D/logs/n_${LABEL}_diary.log"
