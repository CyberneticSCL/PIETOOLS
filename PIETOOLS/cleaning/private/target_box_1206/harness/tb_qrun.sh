#!/usr/bin/env bash
# tb_qrun.sh QUEUE: target-box study 12/06 (scratch). Runs each line TAG<TAB>EXPR
# of QUEUE in its own MATLAB process, one at a time; output to LOGS/TAG.log
# (outside the repository); one row per job in results/runs.tsv. Stops
# launching new jobs once BUDGET seconds have elapsed (workstation rule:
# at most 20 minutes of runs while the maintainer is online) or a STOP file exists.
T="C:/Users/mpeet/AppData/Local/Temp/claude/363c499c6332a503/3e8b02a2-a851-4f29-8488-9ab369ddaa8d/scratchpad/tb1206"
LOGS="C:/Users/mpeet/cuadmm_out/target_box_1206/logs"
BUDGET=1080
Q="$1"
mkdir -p "$LOGS" "$T/results"
T00=$(date +%s)
while IFS=$'\t' read -r tag expr; do
  [ -z "$tag" ] && continue
  case "$tag" in \#*) continue;; esac
  grep -q "^$tag	" "$T/results/runs.tsv" 2>/dev/null && continue
  [ -f "$T/STOP" ] && { echo "STOP file present"; break; }
  el=$(( $(date +%s) - T00 ))
  [ "$el" -gt "$BUDGET" ] && { echo "BUDGET reached at $el s; not starting $tag"; break; }
  s=$(date '+%H:%M:%S'); t0=$(date +%s)
  echo "START $tag $s"
  matlab -batch "$expr" < /dev/null > "$LOGS/$tag.log" 2>&1
  rc=$?
  t1=$(date +%s); e=$(date '+%H:%M:%S')
  pk=$(grep -oE "peak [0-9.]+ GB" "$LOGS/$tag.log" | tail -1)
  printf '%s\t%s\t%s\t%d\t%d\t%s\n' "$tag" "$s" "$e" "$rc" "$((t1-t0))" "$pk" >> "$T/results/runs.tsv"
  echo "END $tag $e exit $rc $((t1-t0)) s $pk"
done < "$Q"
echo "QUEUE DONE $(date '+%H:%M:%S'), elapsed $(( $(date +%s) - T00 )) s"
