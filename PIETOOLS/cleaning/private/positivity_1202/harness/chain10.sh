#!/usr/bin/env bash
# chain10.sh: waits for queue 9 to finish, then runs queue 10.
# MMP, 12/02/2026.
G="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/positivity_1202"
until grep -q "^QUEUE DONE" "$G/logs/runner9.out" 2>/dev/null; do sleep 20; done
bash "$G/harness/pv_qrun.sh" "$G/harness/queue10.txt" > "$G/logs/runner10.out" 2>&1
