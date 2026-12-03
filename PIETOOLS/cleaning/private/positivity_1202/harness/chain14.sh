#!/usr/bin/env bash
# chain14.sh: waits for queue 13 to finish, then runs queue 14.
# MMP, 12/02/2026.
G="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/positivity_1202"
until grep -q "^QUEUE DONE" "$G/logs/runner13.out" 2>/dev/null; do sleep 20; done
bash "$G/harness/pv_qrun.sh" "$G/harness/queue14.txt" > "$G/logs/runner14.out" 2>&1
