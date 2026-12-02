#!/bin/bash
# summ.sh: one table from the workstation results.csv and sol/results_sol.csv,
# with the reference recomputed from the label (the distributed-input
# convention of 11/30 04:03) and the relative gap of the certified value.
REC="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130"
cat "$REC/results.csv" "$REC/sol/results_sol.csv" 2>/dev/null | grep -v '^time,' | awk -F, '
function trg(n,lam,  v,s,N,i,dv,f){ N=4000; s=0; dv=1.0/N; for(i=0;i<N;i++){ v=(i+0.5)*dv; if(lam==0) f=(1-v)^2; else f=((exp(lam*(1-v))-1)/lam)^2; s+=n*v^(n-1)*f*dv } return sqrt(s) }
{
  sh=(NF>=18 && $11 ~ /^ L2 input/)?1:0; label=$2; plant=$3; ex=$4; status=$6; val=$8; nx=$(12+sh); m=$(13+sh); secs=$(15+sh); dw=$(16+sh); note=$(17+sh);
  lam=1; a=1; src=($1 ~ /^20/ && NR>0) ? "" : "";
  if (match(label,/lam[0-9.]+/)) lam=substr(label,RSTART+3,RLENGTH-3)+0;
  if (match(label,/_a[0-9][0-9]+/)) a=substr(label,RSTART+2,RLENGTH-2)+0;
  ref="";
  if (ex=="hinfP" || ex=="hinfQ") {
    if (plant=="ex73") ref=(label ~ /mix/)?0.0995004:((a==2)?0.0363921:0.0684307);
    else if (plant=="ex74") ref=trg(3,lam);
    else if (plant=="tr1") ref=trg(1,lam);
    else if (plant=="tr2") ref=trg(2,lam);
    else if (plant=="ex75") ref=0.0540507;
  }
  gap=(ref!="" && val!="NaN" && val!="")? sprintf("%+.1f%%",(val/ref-1)*100) : "";
  printf "%-34s %-11s %-12s %-10s %-8s %8s %7s %7s %5s %s\n", label, status, val, ref, gap, nx, m, secs, dw, note
}' | sort -k1,1
