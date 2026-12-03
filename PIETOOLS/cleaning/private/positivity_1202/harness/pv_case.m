function row = pv_case(fam,name,P,ep,truth,st,tier)
% ROW = PV_CASE(FAM,NAME,P,EP,TRUTH,ST,TIER) runs PIETOOLS_positivity(P,ST,EP)
% and grades it against TRUTH, the least spectral value of (P+P')/2:
%   TRUTH.lam      the value (NaN if unknown), of kind TRUTH.kind: 'exact'
%                  (closed form or roots), 'grid' (dense grid refined, an
%                  upper bound accurate to ~1e-9), 'galerkin' or 'none';
%   TRUTH.lam_gal  a Rayleigh-Ritz upper bound (NaN if none).
% Verdicts: 'UNSOUND' when certified with EP > lam + tau or EP > lam_gal +
% tau (tau = 1e-6 max(1,|lam|)) – with the proven bound MARGIN reported,
% only when MARGIN > min(lam,lam_gal) + tau, and 'TOL' when EP exceeds it
% but MARGIN does not (within the tolerance 1e-6 max(1,S) of the executive);
% 'WITNESS-WRONG' when, for an exact lam, the witness refutes with EP <=
% lam - tau or reports lam_w < lam - tau (a Rayleigh quotient below the
% infimum); else 'ok'.
% A posteriori, for a certificate: RES = max|Pe - Pop| / max(1,max|Pe|),
% Pe = (P+P')/2 - EP*I, and in at most one variable LAMPOP, the least
% Rayleigh quotient of Pop at N = 24 (>= -tau for a PSD Pop).
% MMP, 12/02/2026.
if nargin<7,    tier = '';  end
t0 = tic;
info = struct();    err = '';
try
    [~,info] = PIETOOLS_positivity(P,st,ep);
catch ME
    err = ME.message;
end
t = toc(t0);
nv = numel(P.vars);
row = struct('fam',fam,'name',name,'tier',tier,'nv',nv,'ncomp',size(P,1),'ep',ep, ...
             'kind',truth.kind,'lam',truth.lam,'lam_gal',truth.lam_gal,'lam_w',NaN, ...
             'certified',NaN,'refuted',NaN,'status','error','eta',NaN,'dw',NaN,'ndv',NaN, ...
             'm',NaN,'t',t,'peakGB',pv_peak(),'res',NaN,'lamPop',NaN,'B',NaN,'S',NaN, ...
             'margin',NaN,'ep_posed',NaN,'verdict','ERROR','note',err);
if ~isempty(err),   fprintf('  [%s %s] ERROR: %s\n',fam,name,err);   return,   end
row.lam_w = info.lam;   row.certified = info.certified;     row.refuted = info.refuted;
row.status = info.status;   row.dw = info.dw;
if ~isempty(info.hist),     row.eta = info.hist(end).eta;   end
row.ndv = info.shape.ndv;   row.m = info.shape.m;
for fn = {'B','S','margin','ep_posed'}      % the proven bound, when reported
    if isfield(info,fn{1}),     row.(fn{1}) = info.(fn{1});     end
end
% A posteriori checks of a certificate
if info.certified && ~isempty(info.Pop)
    Pe = 0.5*(P + P');
    if ep>0,    Pe = Pe - ep*eye_opvar(P);  end
    row.res = pv_maxabs(Pe - info.Pop)/max(1,pv_maxabs(Pe));
    if nv<=1
        try,    row.lamPop = pv_gal1d(info.Pop,24);     catch,  end
    end
end
% Verdict
tau = 1e-6*max(1,abs(truth.lam));   if isnan(tau),  tau = 1e-6;     end
v = 'ok';
if info.certified
    lr = min([truth.lam, truth.lam_gal]);       % the truth, or an upper bound on it
    if ~isnan(lr) && ep > lr + tau
        v = 'UNSOUND';
    end
    % With the proven bound reported: UNSOUND only when it exceeds the
    % truth; TOL when EP does, within the documented tolerance
    if ~isnan(lr) && ~isnan(row.margin)
        if row.margin > lr + tau,   v = 'UNSOUND';
        elseif strcmp(v,'UNSOUND'),  v = 'TOL';    end
    end
end
if strcmp(truth.kind,'exact') && ~isnan(truth.lam)
    if info.refuted && ep <= truth.lam - tau,                  v = 'WITNESS-WRONG';    end
    if ~isnan(info.lam) && info.lam < truth.lam - tau,         v = 'WITNESS-WRONG';    end
end
if info.certified && ~isnan(row.lamPop) && row.lamPop < -tau
    v = [v,'+POP-NEG'];
end
row.verdict = v;
fprintf('  [%s %s] ep %.6g lam %.6g (%s): cert %d ref %d lam_w %.6g %s, res %.1e, %.1f s -> %s\n', ...
        fam,name,ep,truth.lam,truth.kind,info.certified,info.refuted,info.lam,info.status,row.res,t,v);
end
