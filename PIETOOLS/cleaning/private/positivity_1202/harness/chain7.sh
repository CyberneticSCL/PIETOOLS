#!/usr/bin/env bash
# chain7.sh: waits for queue 6 to finish, then runs queue 7.
# MMP, 12/02/2026.
G="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/positivity_1202"
until grep -q "^QUEUE DONE" "$G/logs/runner6.out" 2>/dev/null; do sleep 20; done
bash "$G/harness/pv_qrun.sh" "$G/harness/queue7.txt" > "$G/logs/runner7.out" 2>&1
