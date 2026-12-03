#!/bin/bash
# chol_ab.sh RUN... : times cuADMM's setup and iterations on the kept dumps
# for each CHOLMOD mode of the ~/cuADMM_chol build (reach study 11/29/2026).
# Each RUN is dump:mode:maxit, e.g. dump_hs3d_N1_P_stripped:superkeep:200;
# mode simplicial is the upstream factorization (with the timing prints of
# the copy). Run with the GPU free: a second process on the GPU inflates
# the time per iteration (07:35 runs). Logs: results/chol_<dump>_<mode>.log.
R=/mnt/c/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/cuadmm_reach_1129/results
T=/mnt/c/Users/mpeet/AppData/Local/Temp
for run in "$@"; do
    IFS=: read -r dump mode maxit tmo <<< "$run"     # optional 4th field: timeout (s), default 5400
    tmo=${tmo:-5400}
    log="$R/chol_${dump}_${mode}.log"
    echo "AB start $dump $mode maxit $maxit timeout $tmo $(date +%T)"
    LD_LIBRARY_PATH=/usr/lib/wsl/lib CUADMM_CHOL=$mode timeout "$tmo" \
        "$HOME/cuADMM_chol/build/cuadmm_exe" "$T/cr_$dump/" 1e-6 "$maxit" 15 1 > "$log" 2>&1
    ec=$?
    echo "AB end $dump $mode exit $ec $(date +%T) | $(grep -h 'CHOL mode' "$log") | $(grep -h 'time per iteration' "$log")"
done
