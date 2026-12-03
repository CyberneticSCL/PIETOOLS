#!/usr/bin/env bash
# chain9.sh: waits for queue 8 to finish, then runs queue 9.
# MMP, 12/02/2026.
G="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/positivity_1202"
until grep -q "^QUEUE DONE" "$G/logs/runner8.out" 2>/dev/null; do sleep 20; done
bash "$G/harness/pv_qrun.sh" "$G/harness/queue9.txt" > "$G/logs/runner9.out" 2>&1
