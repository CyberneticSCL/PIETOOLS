#!/bin/bash
# av_queue.sh QUEUE MAXGB: runs av_one('tag') for each line "tag capseconds" of QUEUE (lines starting
# with # skipped), one MATLAB batch at a time, polling its working set every 10 s; a run is stopped at its
# cap or above MAXGB. Progress in logs/<QUEUE>.progress; ends with "QUEUE DONE". 12/03/2026.
Q="$1"; MAXGB="${2:-30}"
A="C:/Users/mpeet/AppData/Local/Temp/claude/363c499c6332a503/af90e0a1-bcff-4e8d-9a24-9aa4c52491cc/scratchpad/auto1203"
P="$A/logs/$(basename $Q .txt).progress"
echo "$(date +%H:%M:%S) QUEUE START $Q" >> "$P"
while read -r tag cap; do
  [ -z "$tag" ] && continue; case "$tag" in \#*) continue;; esac
  cap=${cap:-1140}
  echo "$(date +%H:%M:%S) start $tag (cap ${cap}s)" >> "$P"
  "/c/Program Files/MATLAB/R2025b/bin/matlab.exe" -batch "cd('$A'); av_one('$tag')" > "$A/logs/$tag.out" 2>&1 &
  start=$(date +%s); sleep 10; peak=0; why=exited
  while true; do
    el=$(( $(date +%s) - start ))
    mem=$(powershell -NoProfile -Command "\$p=Get-CimInstance Win32_Process -Filter \"Name='MATLAB.exe'\" | Where-Object { \$_.CommandLine -like \"*av_one('$tag')*\" }; if (\$p) { [math]::Round((\$p | Measure-Object -Property WorkingSetSize -Sum).Sum/1GB,2) } else { -1 }")
    [ "$mem" = "-1" ] && break
    peak=$(awk "BEGIN{m=$peak; if ($mem>m) m=$mem; print m}")
    if [ "$el" -ge "$cap" ] || awk "BEGIN{exit !($mem > $MAXGB)}"; then
      why="STOPPED (t=${el}s, ${mem} GB)"
      powershell -NoProfile -Command "Get-CimInstance Win32_Process -Filter \"Name='MATLAB.exe'\" | Where-Object { \$_.CommandLine -like \"*av_one('$tag')*\" } | ForEach-Object { Stop-Process -Id \$_.ProcessId -Force }"
      echo "$tag,,,,stopped-by-cap,NaN,refused,NaN,NaN,NaN,$el,\"$why\"" >> "$A/av_results.csv"
      break
    fi
    sleep 10
  done
  echo "$(date +%H:%M:%S) end $tag: $why, peak ${peak} GB, $(( $(date +%s) - start )) s" >> "$P"
done < "$Q"
echo "$(date +%H:%M:%S) QUEUE DONE $Q" >> "$P"
