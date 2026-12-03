#!/bin/bash
#SBATCH --job-name=cardal_q3d_N1
#SBATCH --account=grp_mpeet
#SBATCH --partition=public
#SBATCH --qos=public
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --gres=gpu:a100:1
#SBATCH --time=06:20:00
#SBATCH --output=/scratch/mpeet/pietools/reach_1130/logs/%x_%j.out
# sol_cardal_q3d.slurm (reach study, Sol, 12/01/2026; maintainer: "run CARDAL on Sol"): CARDAL on
# the one-field 3-D 'Q' program, on an A100 as cuADMM job 2714346 was, from the same input files.
# Settings of the planned workstation run (h2h_run.sh cardal q3d_N1 16200, KILL_MARGIN 5400):
# -e 1e-6 (CARDAL's residual is relres/17 here, so relres 1.7e-5), -T 16200 s (CPU clock, checked
# only between outer iterations), hard kill at 21,600 s. 2 cores and 32G: the host side is one
# thread, and its host peak on the workstation was 15.5 GiB. Host peak from GNU time; GPU
# memory.used sampled every second (the first sample, before the solver starts, is the base).
set -u
C=/scratch/mpeet/pietools/reach_1130/cardal
EXE=$C/build/cardal
module purge
module load gcc/13.4.0 nvhpc/25.7-cuda-12.9-nompi     # libstdc++ of gcc 13 at run time (Rocky 8's is older)
echo "=== node $(hostname) job ${SLURM_JOB_ID} start $(date -Is)"
nvidia-smi -L
[ -x $EXE ] && [ -s $C/q3d_N1.dat-s ] || { echo "FAIL: no $EXE or no input"; exit 1; }
ldd $EXE | grep "not found" && exit 1
nvidia-smi -i ${CUDA_VISIBLE_DEVICES:-0} --query-gpu=timestamp,index,memory.used,utilization.gpu \
    --format=csv,noheader,nounits -lms 1000 > $C/cardal_q3d_N1.gpu &       # the allocated GPU only
MON=$!
sleep 2
OUT=$C/cardal_q3d_N1.out; rm -rf $OUT
t0=$(date +%s.%N)
/usr/bin/time -v -o $C/cardal_q3d_N1.time timeout 21600 stdbuf -oL -eL $EXE -f $C/q3d_N1.dat-s \
    -e 1e-6 -T 16200 -O $OUT > $C/cardal_q3d_N1.log 2>&1
rc=$?
t1=$(date +%s.%N)
kill $MON 2>/dev/null; sleep 1
base=$(head -1 $C/cardal_q3d_N1.gpu | awk -F', ' '{print $3}')
peak=$(awk -F', ' '{print $3}' $C/cardal_q3d_N1.gpu | sort -n | tail -1)
util=$(awk -F', ' '$3 > 1000 {s += $4; n++} END {if (n) printf "%.1f", s/n}' $C/cardal_q3d_N1.gpu)
rss=$(awk -F': ' '/Maximum resident/{printf "%d", $2/1024}' $C/cardal_q3d_N1.time)
printf 'H2H cardal q3d_N1 (Sol A100) exit %d wall %.1f s GPU base %s MiB peak %s MiB (+%s) mean util %s%% host peak RSS %s MiB\n' \
    $rc $(awk -v a=$t0 -v b=$t1 'BEGIN{print b-a}') $base $peak $((peak-base)) "$util" "$rss"
tail -25 $C/cardal_q3d_N1.log
ls -la $OUT 2>/dev/null
exit $rc
