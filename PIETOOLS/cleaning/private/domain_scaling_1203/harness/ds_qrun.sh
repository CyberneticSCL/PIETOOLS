#!/usr/bin/env bash
# ds_qrun.sh QUEUE: runs, one MATLAB process at a time, each line
# TAG<TAB>EXPR of QUEUE whose TAG is not yet in results/runs.tsv: EXPR in
# the harness folder, its output in logs/TAG.log; one row per job in
# runs.tsv (tag, start, end, exit, seconds, last peak line of the log).
# Lines starting with # are skipped. Exits after the last line.
# As pv_qrun.sh of positivity_1202. MMP, 12/03/2026.
G="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/domain_scaling_1203"
Q="$1"
mkdir -p "$G/logs" "$G/results"
while IFS=$'\t' read -r tag expr; do
  [ -z "$tag" ] && continue
  case "$tag" in \#*) continue;; esac
  grep -q "^$tag	" "$G/results/runs.tsv" 2>/dev/null && continue
  s=$(date '+%H:%M:%S'); t0=$(date +%s)
  echo "START $tag $s"
  matlab -batch "cd('$G/harness'); $expr" < /dev/null > "$G/logs/$tag.log" 2>&1
  rc=$?
  t1=$(date +%s); e=$(date '+%H:%M:%S')
  pk=$(grep -oE "peak [0-9.]+ GB" "$G/logs/$tag.log" | tail -1)
  printf '%s\t%s\t%s\t%d\t%d\t%s\n' "$tag" "$s" "$e" "$rc" "$((t1-t0))" "$pk" >> "$G/results/runs.tsv"
  echo "END $tag $e exit $rc $((t1-t0)) s $pk"
done < "$Q"
echo "QUEUE DONE $(date '+%H:%M:%S')"
