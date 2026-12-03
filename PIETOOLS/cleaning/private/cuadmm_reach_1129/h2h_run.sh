#!/bin/bash
# h2h_run.sh SOLVER PROG CAP: one run of the head-to-head of 11/30/2026 on
# the workstation GPU. SOLVER: cuadmm | cardal | culorads | cuhallar; PROG:
# q2d_N2 | q2d_N4 (cuADMM reads its input files from %TEMP%/cr_h2h_<PROG>,
# the others the SDPA conversion ~/h2h/<PROG>.dat-s); CAP: seconds. Extra
# arguments go to the solver (cuHALLaR: --trace_bound). GPU memory.used is
# sampled every second; the result line reports the peak above the
# pre-run reading. Logs and solutions in ~/h2h/<SOLVER>_<PROG>*.
solver=$1; prog=$2; cap=$3; shift 3
H=~/h2h; mkdir -p $H
T=/mnt/c/Users/mpeet/AppData/Local/Temp/cr_h2h_$prog
export LD_LIBRARY_PATH=/usr/lib/wsl/lib
log=$H/${solver}_$prog.log; out=$H/${solver}_$prog.out; rm -rf "$out"
base=$(nvidia-smi --query-gpu=memory.used --format=csv,noheader,nounits | head -1)
nvidia-smi --query-gpu=memory.used,utilization.gpu --format=csv,noheader,nounits -lms 1000 > $H/${solver}_$prog.gpu &
mon=$!
t0=$(date +%s.%N)
# 02:52 fixes after the first pass: cuLoRADS needs an existing output
# directory; CARDAL from its Release build (CARDAL_BIN overrides; build13
# needs the CUDA 13 runtime); cuHALLaR reads one PSD block (<PROG>_1blk).
cb=${CARDAL_BIN:-$HOME/solvers/CARDAL/build_rel/cardal}
# 03:00: host peak memory too (maintainer: "always also report peak memory
# usage"): GNU time's maximum resident set of the solver process tree
tf=$H/${solver}_$prog.time;  TV="/usr/bin/time -v -o $tf"
case $solver in
  # CUADMM_DUMP=0 for the short memory runs: dump_sol 1 would overwrite the converged X_opt.txt
  cuadmm)   $TV timeout $((cap+60)) ~/cuADMM/build/cuadmm_exe "$T/" 1e-6 ${CUADMM_MAXIT:-12000} 15 ${CUADMM_DUMP:-1} > $log 2>&1 ;;
  # line-buffered: CARDAL overran -T on the four-field program and its buffered log died with it (03:09)
  # KILL_MARGIN (21:45): CARDAL checks -T only between outer iterations (up to ~1 h each on the 3-D program)
  cardal)   LD_LIBRARY_PATH=$HOME/cuda-13/lib64:$LD_LIBRARY_PATH $TV timeout $((cap+${KILL_MARGIN:-60})) stdbuf -oL -eL $cb -f $H/$prog.dat-s \
              -e 1e-6 -T $cap -O $out "$@" > $log 2>&1 ;;
  culorads) mkdir -p $out
            ( cd ~/solvers/cuLoRADS/cuLoRADS_v1.0.0_beta && GLIBC_TUNABLES=glibc.rtld.execstack=2 CUDA_VISIBLE_DEVICES=0 \
              $TV timeout $((cap+120)) ./bin/cuLoRADS --filePath $H/$prog.dat-s --timeSecLimit $cap --phase1Tol 1e-6 \
              --phase2Tol 1e-6 --optSense 1 --reoptLevel 0 --outputPath $out "$@" ) > $log 2>&1 ;;
            # reoptLevel 0 (03:22): its re-optimization ignores timeSecLimit, so the four-field run was killed unsaved
  cuhallar) ( cd ~/solvers/cuHALLaR/cuHALLaR && CUDA_VISIBLE_DEVICES=0 $TV timeout $((cap+120)) ./bin/cuHallar \
              -i $H/${prog}_1blk.dat-s --time_limit $cap --eps_pfeas 1e-6 --eps_gap 1e-6 -p $out.primal.txt \
              -d $out.dual.txt "$@" ) > $log 2>&1 ;;
esac
rc=$?
t1=$(date +%s.%N)
kill $mon 2>/dev/null; sleep 1
peak=$(cut -d, -f1 $H/${solver}_$prog.gpu | sort -n | tail -1)
rss=$(awk -F': ' '/Maximum resident/{printf "%d", $2/1024}' $tf 2>/dev/null)
printf 'H2H %s %s exit %d wall %.1f s GPU base %s MiB peak %s MiB (+%s) host peak RSS %s MiB\n' $solver $prog $rc \
    $(echo "$t1 - $t0" | bc) $base $peak $((peak-base)) "${rss:-?}"
