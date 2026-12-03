#!/bin/bash
# ab_time.sh DUMP MAXIT ROUNDS: times cuADMM's setup and iterations on the kept
# dump %TEMP%/cr_<DUMP> under the installed build (~/cuADMM) and the copy
# ~/cuADMM_chol in modes super and superresym, alternating the three in each
# of ROUNDS rounds (drift in machine load spreads over all three), after one
# short run of the copy in simplicial mode for the entries stored in L.
# Reach study, 11/29/2026 (evening). Logs: results/time_<DUMP>_<arm>_<round>.log;
# one TIME line per run on stdout.
R=/mnt/c/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/cuadmm_reach_1129/results
T=/mnt/c/Users/mpeet/AppData/Local/Temp
dump=$1; maxit=$2; rounds=$3
export LD_LIBRARY_PATH=/usr/lib/wsl/lib
run () {    # run ARM ROUND MAXIT
    local arm=$1 k=$2 it=$3 exe mode log
    case $arm in
        installed) exe="$HOME/cuADMM/build/cuadmm_exe"; mode= ;;
        *)         exe="$HOME/cuADMM_chol/build/cuadmm_exe"; mode=$arm ;;
    esac
    log="$R/time_${dump}_${arm}_${k}.log"
    CUADMM_CHOL=$mode timeout 1800 "$exe" "$T/cr_$dump/" 1e-6 "$it" 15 1 > "$log" 2>&1
    echo "TIME $arm round $k exit $? $(date +%T) | $(grep -h 'CUADMM_TIMING' "$log" | cut -d' ' -f1-7)" \
         "| $(grep -h 'CHOL stored' "$log") | $(grep -E "^ *$it \|" "$log" | tr -s ' ')"
}
run simplicial 0 20
for k in $(seq 1 "$rounds"); do
    for arm in installed super superresym; do run $arm "$k" "$maxit"; done
done
