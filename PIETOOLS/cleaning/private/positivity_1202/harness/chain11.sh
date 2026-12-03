#!/usr/bin/env bash
# chain11.sh: waits for queue 10 to finish, then runs queue 11.
# MMP, 12/02/2026.
G="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/positivity_1202"
until grep -q "^QUEUE DONE" "$G/logs/runner10.out" 2>/dev/null; do sleep 20; done
bash "$G/harness/pv_qrun.sh" "$G/harness/queue11.txt" > "$G/logs/runner11.out" 2>&1
