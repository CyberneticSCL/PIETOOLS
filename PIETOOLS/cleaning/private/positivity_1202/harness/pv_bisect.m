function [row,probes] = pv_bisect(fam,name,P,truth,st,tier,nstep)
% [ROW,PROBES] = PV_BISECT(FAM,NAME,P,TRUTH,ST,TIER,NSTEP) the largest
% certified margin EP* of P in the settings ST, by bisection on the target
% margin between lam - W (or lam - 4W) and lam, W = max(1,|lam|), lam =
% TRUTH.lam (or TRUTH.lam_gal), with NSTEP steps: resolution W/2^NSTEP.
% ROW: fam, name, tier, nv, ncomp, kind, lam, epstar, gap = lam - epstar
% (NaN when lam - 4W is not certified), nprobe, unsound (probes graded
% UNSOUND), t (seconds), peakGB, ndv and m of the last certified probe.
% PROBES: the PV_CASE rows of every probe.
% MMP, 12/02/2026.
ref = truth.lam;    if isnan(ref),  ref = truth.lam_gal;    end
W = max(1,abs(ref));
probes = [];    lo = NaN;   last = [];  t0 = tic;
for w = [1 4]
    r = pv_target(fam,sprintf('%s t%+.6g',name,ref-w*W),P,truth,ref-w*W,st,tier);
    probes = [probes, r]; %#ok<AGROW>
    if r.certified==1,  lo = ref - w*W;     last = r;   break,  end
end
hi = ref;
if ~isnan(lo)
    for k = 1:nstep
        mid = (lo + hi)/2;
        r = pv_target(fam,sprintf('%s t%+.6g',name,mid),P,truth,mid,st,tier);
        probes = [probes, r]; %#ok<AGROW>
        if r.certified==1,  lo = mid;   last = r;   else,   hi = mid;   end
    end
end
nd = NaN;   m = NaN;    if ~isempty(last),  nd = last.ndv;  m = last.m;     end
row = struct('fam',fam,'name',name,'tier',tier,'nv',numel(P.vars),'ncomp',size(P,1),'kind',truth.kind, ...
             'lam',ref,'epstar',lo,'gap',ref-lo,'nprobe',numel(probes), ...
             'unsound',sum(strncmp({probes.verdict},'UNSOUND',7)),'t',toc(t0),'peakGB',pv_peak(), ...
             'ndv',nd,'m',m);
fprintf('  [%s %s %s] lam %.6g, EP* %.6g, gap %.3g, %d probes, %.1f s\n',fam,name,tier,ref,lo,ref-lo,numel(probes),row.t);
end
