#!/usr/bin/env bash
# chain12.sh: waits for queue 11 to finish, then runs queue 12.
# MMP, 12/02/2026.
G="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/positivity_1202"
until grep -q "^QUEUE DONE" "$G/logs/runner11.out" 2>/dev/null; do sleep 20; done
bash "$G/harness/pv_qrun.sh" "$G/harness/queue12.txt" > "$G/logs/runner12.out" 2>&1
