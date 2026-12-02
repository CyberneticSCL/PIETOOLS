#!/bin/bash
# sol_fetch.sh: copies results.csv and the diaries of the Sol jobs into
# sol/ here, prints the queue and the rows.
REC="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130"
mkdir -p "$REC/sol"
scp -q -o BatchMode=yes "sol:/scratch/mpeet/pietools/nd1130/jobs/results.csv" "$REC/sol/results_sol.csv" 2>/dev/null
scp -q -o BatchMode=yes "sol:/scratch/mpeet/pietools/nd1130/jobs/*_diary.log" "$REC/sol/" 2>/dev/null
ssh -o BatchMode=yes sol "squeue -u mpeet -o '%.10i %.14j %.2t %.10M %.6C %.8m %R' | grep -v q3d_N1; for f in /scratch/mpeet/pietools/nd1130/jobs/nd1130_*.out; do l=\$(grep -m1 'sol_study: label' \$f | sed 's/.*label \([^,]*\),.*/\1/'); s=\$(grep -cE 'matlab exit' \$f); echo \"\$(basename \$f) \$l exit:\$s \$(grep -E 'STOP|Out of memory|Error' \$f | head -1)\"; done" 2>&1 | grep -viE "post-quantum|store now|openssh.com/pq|^[*]"
echo "===== results_sol.csv"
cut -d, -f2,6,7,8,9,11,12,13,15,16,17 "$REC/sol/results_sol.csv" | column -t -s,
