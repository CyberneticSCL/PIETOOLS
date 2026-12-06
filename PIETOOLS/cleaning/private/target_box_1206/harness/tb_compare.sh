#!/usr/bin/env bash
# tb_compare.sh: tables of the target-box study 12/06, [0,1] (t01) against [-1,1] (tsym).
T="C:/Users/mpeet/AppData/Local/Temp/claude/363c499c6332a503/3e8b02a2-a851-4f29-8488-9ab369ddaa8d/scratchpad/tb1206/results"
med() { sort -g | awk '{a[NR]=$1} END {if (NR==0) {print "-"; exit} if (NR%2) print a[(NR+1)/2]; else print (a[NR/2]+a[NR/2+1])/2}'; }

echo "== Stock executives, version c (PIE carried to the target box by U), default settings"
printf '%-4s %-5s %4s %9s %8s %6s %10s %10s %10s %10s %8s %7s\n' fam tgt rows truecert wrongcert miss medB/S maxB/S maxeta maxgainerr time_s peakGB
for f in D R G D2; do for t in t01 tsym; do
  F="$T/${f}_$t.csv"; [ -f "$F" ] || { printf '%-4s %-5s (missing)\n' $f $t; continue; }
  gawk -v FPAT='([^,]*)|("[^"]*")' -v fam=$f -v tg=$t '
    NR==1 {next}
    { for (i=1;i<=NF;i++) gsub(/"/,"",$i)
      n++; exe=$2; cert=($14+0==1); verdict=$39; tt=$33+$34+$35+$36+$37; time+=tt; if ($38+0>pk+0) pk=$38+0
      istrue = (exe=="stab") ? ($9+0 < $12+0) : 1
      if (cert && istrue) tc++; if (verdict=="WRONG") w++; if (verdict=="miss") m++
      if (cert) { if ($29!="NaN" && $29!="") print $29+0 > "/dev/stderr"; if ($17!="NaN" && $17+0>me+0) me=$17+0
                  if (exe=="hinf" && $13>0) { e=($22-$13)/$13; if (e<0) e=-e; if (e>ge) ge=e } } }
    END { printf "%-4s %-5s %4d %9d %8d %6d", fam, tg, n, tc, w, m; printf " MEDMAX %10.2e %10.2e %8.1f %7.2f\n", me, ge, time, pk }' "$F" 2> "$T/.rel_${f}_${t}" | {
      read -r line; rels=$(cat "$T/.rel_${f}_${t}" 2>/dev/null)
      md=$(echo "$rels" | grep -v '^$' | med); mx=$(echo "$rels" | grep -v '^$' | sort -g | tail -1)
      echo "$line" | sed "s/MEDMAX/$(printf '%10s %10s' "$md" "${mx:--}")/"; }
done; done

echo
echo "== PIETOOLS_positivity, light tier, offsets d = (EP - lam)/max(1,|lam|) in {-0.1,-1e-2,-1e-3,-1e-5} (true) and {+1e-5,..,+0.1} (false)"
printf '%-6s %-5s %4s %12s %10s %8s %10s %10s %9s %8s %7s\n' fam tgt rows cert_true certfalse escal medB/S maxB/S maxres time_s peakGB
for fam in F1x F6x G1 G9 G14 H7 S10; do for t in t01 tsym; do
  F=$(ls "$T/pv_$t"/E_${fam}.csv "$T/pv_$t"/D_${fam}*.csv 2>/dev/null | head -1)
  [ -n "$F" ] || { printf '%-6s %-5s (missing)\n' $fam $t; continue; }
  gawk -v FPAT='([^,]*)|("[^"]*")' -v fam=$fam -v tg=$t '
    NR==1 {next}
    { for (i=1;i<=NF;i++) gsub(/"/,"",$i)
      n++; name=$2; cert=($11+0==1); time+=$18; if ($19+0>pk+0) pk=$19+0
      d="";  if (match(name,/ d([+-][0-9.e+-]+)/,mm)) d=mm[1]
      istrue = (d!="" && substr(d,1,1)=="-")
      if (d=="") istrue = ($6+0 < $8+0)
      if (istrue) nt++; else nf++
      if (cert && istrue) ct++; if (cert && !istrue) cf++
      if (cert && $25!="" && $25!="NaN" && $25+0 > $6+1e-12) esc++
      if (cert && $22!="NaN" && $23!="NaN" && $23+0>0) { r=($22+0)/($23+0); print r > "/dev/stderr" }
      if (cert && $20+0>mr) mr=$20+0 }
    END { printf "%-6s %-5s %4d %5d/%-6d %10d %8d MEDMAX %9.1e %8.1f %7.2f\n", fam, tg, n, ct, nt, cf, esc, mr, time, pk }' "$F" 2> "$T/.relp_${fam}_$t" | {
      read -r line; rels=$(cat "$T/.relp_${fam}_$t" 2>/dev/null)
      md=$(echo "$rels" | grep -v '^$' | med); mx=$(echo "$rels" | grep -v '^$' | sort -g | tail -1)
      echo "$line" | sed "s/MEDMAX/$(printf '%10s %10s' "$md" "${mx:--}")/"; }
done; done
