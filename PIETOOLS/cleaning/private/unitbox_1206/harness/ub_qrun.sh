#!/usr/bin/env bash
# ub_qrun.sh QUEUE: unit-box integration tests 12/06 (scratch). Each line TAG<TAB>EXPR in its own MATLAB
# process, one at a time; output to LOGS/TAG.log (outside the repository); one row per job in results/runs.tsv.
T="C:/Users/mpeet/AppData/Local/Temp/claude/363c499c6332a503/3e8b02a2-a851-4f29-8488-9ab369ddaa8d/scratchpad/unitbox_1206"
LOGS="C:/Users/mpeet/cuadmm_out/unitbox_1206/logs"
Q="$1"
mkdir -p "$LOGS" "$T/results"
T00=$(date +%s)
while IFS=$'\t' read -r tag expr; do
  [ -z "$tag" ] && continue
  case "$tag" in \#*) continue;; esac
  grep -q "^$tag	" "$T/results/runs.tsv" 2>/dev/null && continue
  [ -f "$T/STOP" ] && { echo "STOP file present"; break; }
  s=$(date '+%H:%M:%S'); t0=$(date +%s)
  echo "START $tag $s"
  matlab -batch "cd('$T/harness'); $expr" < /dev/null > "$LOGS/$tag.log" 2>&1
  rc=$?
  t1=$(date +%s); e=$(date '+%H:%M:%S')
  pk=$(grep -oE "peak [0-9.]+ GB" "$LOGS/$tag.log" | tail -1)
  printf '%s\t%s\t%s\t%d\t%d\t%s\n' "$tag" "$s" "$e" "$rc" "$((t1-t0))" "$pk" >> "$T/results/runs.tsv"
  echo "END $tag $e exit $rc $((t1-t0)) s $pk"
done < "$Q"
echo "QUEUE DONE $(date '+%H:%M:%S'), elapsed $(( $(date +%s) - T00 )) s"
