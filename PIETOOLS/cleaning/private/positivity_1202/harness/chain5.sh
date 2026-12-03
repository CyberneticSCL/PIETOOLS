#!/usr/bin/env bash
# chain5.sh: after queue 3, install the executive with the operator-norm
# gate and the updated test in the export, move the coefficient-gate
# results of the 1-D sweeps to results/coefgate/, run queue 5, then
# queue 4. MMP, 12/02/2026.
G="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/positivity_1202"
R="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS"
H="C:/Users/mpeet/AppData/Local/Temp/claude/363c499c6332a503/3e8b02a2-a851-4f29-8488-9ab369ddaa8d/scratchpad/head_be7afdc6/PIETOOLS"
until grep -q "QUEUE DONE" "$G/logs/runner3.out" 2>/dev/null; do sleep 30; done
cp "$R/executives/PIETOOLS_positivity.m" "$H/executives/"
cp "$R/testing_codes/private/executives/tests/test_positivity.m" "$H/testing_codes/private/executives/tests/"
mkdir -p "$G/results/coefgate"
for f in "$G"/results/A_F*_light.csv "$G"/results/E_F1x.csv "$G"/results/E_F6x.csv; do [ -f "$f" ] && mv "$f" "$G/results/coefgate/"; done
echo "INSTALLED $(date '+%H:%M:%S')"
bash "$G/harness/pv_qrun.sh" "$G/harness/queue5.txt" > "$G/logs/runner5.out" 2>&1
bash "$G/harness/pv_qrun.sh" "$G/harness/queue4.txt" > "$G/logs/runner4.out" 2>&1
echo "CHAIN DONE $(date '+%H:%M:%S')"
