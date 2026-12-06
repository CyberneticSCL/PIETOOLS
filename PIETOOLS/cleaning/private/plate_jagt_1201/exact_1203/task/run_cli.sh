#!/bin/bash
# run_cli.sh <maxsec> <maxGB>: MOSEK 11 command-line tool on task/plate_asis.task, one
# interior-point iteration, 8 threads; polls the working set of mosek.exe every 5 s and
# stops it after <maxsec> s or above <maxGB> GB. Log task/cli.log. 12/04/2026.
MAXSEC="$1"; MAXGB="$2"
D="C:/Users/mpeet/AppData/Local/Temp/claude/363c499c6332a503/af90e0a1-bcff-4e8d-9a24-9aa4c52491cc/scratchpad/platedj/task"
"/c/Program Files/Mosek/11.0/tools/platform/win64x86/bin/mosek.exe" -d MSK_IPAR_READ_TASK_IGNORE_PARAM MSK_ON \
  -d MSK_IPAR_INTPNT_MAX_ITERATIONS 1 -d MSK_IPAR_NUM_THREADS 8 "$D/plate_asis.task" > "$D/cli.log" 2>&1 &
start=$(date +%s); peak=0; sleep 5
while true; do
  el=$(( $(date +%s) - start ))
  mem=$(powershell -NoProfile -Command "\$p = Get-Process -Name mosek -ErrorAction SilentlyContinue; if (\$p) { [math]::Round((\$p | Measure-Object -Property WorkingSet64 -Sum).Sum/1GB,2) } else { -1 }")
  if [ "$mem" = "-1" ]; then echo "mosek exited at t=${el}s"; break; fi
  peak=$(awk "BEGIN{m=$peak; if ($mem>m) m=$mem; print m}")
  if [ $((el % 30)) -lt 5 ]; then echo "t=${el}s mem=${mem}GB"; fi
  if [ "$el" -ge "$MAXSEC" ] || awk "BEGIN{exit !($mem > $MAXGB)}"; then
    echo "STOP at t=${el}s mem=${mem}GB"; powershell -NoProfile -Command "Stop-Process -Name mosek -Force"; break
  fi
  sleep 5
done
echo "peak working set ${peak} GB"
