#!/usr/bin/env bash
# ue_cmp_blocks.sh STOCK.csv EDIT.csv: the BLOCKCHECK rows of the stock tree
# and of the edited tree side by side, joined on (lib, id, test): verdict,
# gamma, decision variables, seconds, and gamma(edit)/gamma(stock) - 1.
# Prints a summary line: rows, same verdict, verdict changes, largest
# |relative gamma change|. MMP, 12/03/2026.
awk -F, 'FNR==1{next} NR==FNR{k=$1 SUBSEP $2 SUBSEP $3; v[k]=$6; g[k]=$11; n[k]=$12; s[k]=$13; next}
  {k=$1 SUBSEP $2 SUBSEP $3; if(!(k in v)){print "only in edit:",$1,$2,$3; next}
   d=""; if(g[k]!="NaN" && $11!="NaN" && g[k]+0!=0){d=($11-g[k])/g[k]; if(d<0)d=-d; if(d>mx){mx=d; mk=$2" "$3}}
   same=(v[k]==$6); if(same) ns++; else {nc++; chg=chg sprintf("  %s %s %s: %s -> %s\n",$1,$2,$3,v[k],$6)}
   printf "%-6s %-6s %-15s %-10s %-10s gamma %-12s %-12s rel %-9s ndv %s/%s  s %s/%s\n",$1,$2,$3,v[k],$6,g[k],$11,(d==""?"-":sprintf("%.1e",d)),n[k],$12,s[k],$13; nr++}
  END{printf "ROWS %d, same verdict %d, changed %d; largest |gamma change| %.2e (%s)\n%s",nr,ns,nc,mx,mk,chg}' "$1" "$2"
