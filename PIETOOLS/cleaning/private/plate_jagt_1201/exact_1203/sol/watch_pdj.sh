#!/bin/bash
# watch_pdj.sh <jobid> [maxpolls]: polls Sol every 300 s; exits when MOSEK has printed
# its factor statistics and 2 iteration lines, or the job has left the queue.
J="$1"; N="${2:-72}"; F="/scratch/mpeet/pietools/platedj/logs/pdj_${J}.out"
filt() { grep -viE "post-quantum|store now|openssh.com/pq|^\*"; }
for i in $(seq 1 "$N"); do
  r=$(timeout 90 ssh -o ConnectTimeout=30 sol "s=\$(squeue -j $J -h -o '%T %M %R' 2>/dev/null); echo \"Q:\${s:-GONE}\"; if [ -f $F ]; then echo F:\$(grep -c 'Factor.*dense dim' $F); echo I:\$(awk '/ITE PFEAS/{f=1;next} f&&/^[0-9]+ +[-0-9]/{n++} END{print n+0}' $F); fi" 2>/dev/null | filt)
  q=$(echo "$r" | sed -n 's/^Q://p'); fa=$(echo "$r" | sed -n 's/^F://p'); it=$(echo "$r" | sed -n 's/^I://p')
  echo "$(date +%H:%M) poll $i: ${q:-ssh failed} factor=${fa:-0} iterations=${it:-0}"
  if [ "$q" = "GONE" ] || { [ "${fa:-0}" -ge 1 ] && [ "${it:-0}" -ge 2 ]; }; then break; fi
  sleep 300
done
timeout 120 ssh sol "sacct -j $J --format=JobID,State,Elapsed,MaxRSS,NodeList -n | head -3; echo ======; grep -E 'STEP|Old A|New A|Size:|Optimizer|Factor|Presolve|Constraints|Semi-definite|Scalar|Eliminator|Lin. dep|ITE|^[0-9]+ +[-0-9]|RESULT|rror|Problem status|Solution status|Viol|=== ' $F | tail -60" 2>&1 | filt
