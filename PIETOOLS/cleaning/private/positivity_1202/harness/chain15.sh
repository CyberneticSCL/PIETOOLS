#!/usr/bin/env bash
# chain15.sh: waits for queue 14 to finish, then runs queue 15.
# MMP, 12/02/2026.
G="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/positivity_1202"
until grep -q "^QUEUE DONE" "$G/logs/runner14.out" 2>/dev/null; do sleep 20; done
bash "$G/harness/pv_qrun.sh" "$G/harness/queue15.txt" > "$G/logs/runner15.out" 2>&1
