#!/usr/bin/env bash
# ds_tables.sh CSV [stab|gain]: markdown tables of a sweep CSV (columns as
# DS_ROW). stab: one row per domain, for versions a, b, c: true cases
# certified, false cases certified (and of those passing the eta gate), the
# largest eta, relres, B/S and lmax(X)/S over certified rows. gain: one row
# per domain and lam/lam*, gam/gam* - 1 for a, b, c (* not certified), eta,
# relres and B/S of a. MMP, 12/03/2026.
F="$1"; M="${2:-stab}"
if [ "$M" = "stab" ]; then
awk -F, 'NR>1{gsub(/"/,""); d=sprintf("[%g,%g]",$5,$5+$6); if($7!="NaN") d=d sprintf("x[%g,%g]",$7,$7+$8);
  if(!(d in seen)){seen[d]=1; ord[++n]=d}; v=$11; k=d SUBSEP v; tru=($10<1); c=($14==1);
  if(tru){nt[k]++; if(c)ct[k]++} else {nf[k]++; if(c)cf[k]++; if(c && $15==1) gf[k]++};
  if(c){ if($17>me[k])me[k]=$17; if($18>mr[k])mr[k]=$18; s=$28+0; if(s!=0){q=$29+0; if(q>mq[k])mq[k]=q; l=$30/s; if(l>ml[k])ml[k]=l}} }
  function f(x){ return (x=="" ? "–" : sprintf("%.1e",x)) }
  function g(x){ return (x=="" || x<=0 ? "≤ 0" : sprintf("%.1e",x)) }
  END{
  print "| domain | true cert. a / b / c | false cert. a / b / c (a passing the gate) | max eta a / b / c | max relres a / b / c | max B/S a / b / c | max lmax(X)/S a |";
  print "|---|---|---|---|---|---|---|";
  for(i=1;i<=n;i++){d=ord[i]; a=d SUBSEP "a"; b=d SUBSEP "b"; c=d SUBSEP "c";
    printf "| %s | %d/%d / %d/%d / %d/%d | %d / %d / %d of %d (%d) | %s / %s / %s | %s / %s / %s | %s / %s / %s | %s |\n", d,
      ct[a],nt[a],ct[b],nt[b],ct[c],nt[c], cf[a],cf[b],cf[c],nf[a],gf[a],
      f(me[a]),f(me[b]),f(me[c]), f(mr[a]),f(mr[b]),f(mr[c]), f(mq[a]),f(mq[b]),f(mq[c]), g(ml[a]) }}' "$F"
else
awk -F, 'NR>1{gsub(/"/,""); d=sprintf("[%g,%g]",$5,$5+$6); k=d SUBSEP $10; if(!(k in seen)){seen[k]=1; ord[++n]=k; gs[k]=$13};
  v=$11; gp[k,v]=sprintf("%+.1e%s",$23,($14==1?"":"*")); if(v=="a"){ea[k]=$17; ra[k]=$18; ba[k]=$29; st[k]=$16}}
  END{ print "| domain | lam/lam* | gam* | gam/gam* - 1: a | b | c | a: status, eta, relres, B/S |";
  print "|---|---|---|---|---|---|---|";
  for(i=1;i<=n;i++){k=ord[i]; split(k,p,SUBSEP);
    printf "| %s | %g | %.6g | %s | %s | %s | %s, %.1e, %.1e, %s |\n", p[1],p[2],gs[k],gp[k,"a"],gp[k,"b"],gp[k,"c"],st[k],ea[k],ra[k],(ba[k]=="NaN"?"–":sprintf("%.1e",ba[k])) }}' "$F"
fi
