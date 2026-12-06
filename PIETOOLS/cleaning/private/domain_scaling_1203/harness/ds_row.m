function row = ds_row(exe,kind,dom,lam,ver,st,tag)
% ROW = DS_ROW(EXE,KIND,DOM,LAM,VER,ST,TAG) one run of a stock executive on
% the system KIND of DS_SYS on the box DOM with reaction LAM, in version
%   'a'  the PIE of the PDE on DOM (convert), as a user poses it;
%   'b'  the PIE of the PDE carried to [0,1]^nv by the change of variables;
%   'c'  the PIE of 'a' carried to the unit box by U (DS_UNITPIE);
% EXE 'stab': PIETOOLS_stability(PIE,ST,'P'); 'hinf':
% PIETOOLS_Hinf_gain(PIE,ST,'Q'). ST [] takes the default of the executive.
% The certificate is checked in function space (DS_CHECK): the derivative
% inequality T'PA + A'PT <= 0 (stability) or the KYP operator K <= 0
% (gain), each against its slack; in 1-D also the Galerkin Rayleigh
% quotients of the solved operators.
% Verdicts: stability, truth lam* exact: 'WRONG' certified with lam > lam*,
% 'miss' not certified with lam < lam*, else 'ok'; gain, truth gam* exact:
% 'WRONG' certified with gam < gam*(1 - 1e-6), 'miss' not certified, else
% 'ok'. The flag 'certified' is that of the executive (status 'optimal' or
% 'inaccurate'); gate is status 'optimal' with SDP residual eta <= 1e-7.
% MMP, 12/03/2026.
nv = size(dom,1);
row = struct('tag',tag,'exe',exe,'kind',kind,'nv',nv,'a1',dom(1,1),'L1',diff(dom(1,:)), ...
             'a2',NaN,'L2',NaN,'lam',lam,'ratio',NaN,'ver',ver,'lamstar',NaN,'gamstar',NaN, ...
             'certified',NaN,'gate',NaN,'status','error','eta',NaN,'relres',NaN,'dw',NaN, ...
             'ndv',NaN,'m',NaN,'gam',NaN,'gap',NaN,'gain_lb',NaN,'maxre',NaN, ...
             'res',NaN,'B',NaN,'S',NaN,'rel',NaN,'lmaxX',NaN,'lminP',NaN,'errmap',0, ...
             'tconv',NaN,'tb',NaN,'ts',NaN,'t',NaN,'tchk',NaN,'peakGB',NaN,'verdict','ERROR','note','');
if nv>1,    row.a2 = dom(2,1);  row.L2 = diff(dom(2,:));    end
if strcmp(exe,'stab'),  sk = kind;  else,   sk = 'G';   end
% The PIE of the version
t0 = tic;
try
    vb = 'a';   if strcmp(ver,'b'),  vb = 'b';   end
    [PIE,tr] = ds_sys(sk,dom,lam,vb);
    if strcmp(ver,'c')
        [PIE,err] = ds_unitpie(PIE);
        row.errmap = sum(cellfun(@(f) err.(f),fieldnames(err)));
    end
catch ME
    row.note = ['build: ',ME.message];  row.peakGB = ds_peak();
    fprintf('  [%s] ERROR %s\n',tag,row.note);     return
end
row.tconv = toc(t0);
row.lamstar = tr.lamstar;   row.gamstar = tr.gam;   row.ratio = lam/tr.lamstar;
% The executive
t0 = tic;
try
    if strcmp(exe,'stab')
        [prog,P,info] = PIETOOLS_stability(PIE,st,'P');
    else
        [prog,R,gam,info] = PIETOOLS_Hinf_gain(PIE,st,'Q');
    end
catch ME
    row.t = toc(t0);    row.note = ['exec: ',ME.message];   row.peakGB = ds_peak();
    fprintf('  [%s] ERROR %s\n',tag,row.note);     return
end
row.t = toc(t0);
h = info.hist(end);
row.certified = info.certified;     row.status = info.status;
row.eta = h.eta;    row.relres = h.relres;  row.ndv = h.ndv;    row.m = h.m;    row.dw = info.dw;
row.tb = sum([info.hist.t_build]);  row.ts = sum([info.hist.t_solve]);
row.gate = strcmp(info.status,'optimal') && h.eta<=1e-7;
% The certificate in function space, when the solver returned a point
t1 = tic;
if any(strcmp(info.status,{'optimal','inaccurate'}))
    if strcmp(exe,'stab'),  c = ds_check(prog,info.aux.Dm,info.aux.Nm,info.aux.Pm);
    else,                   c = ds_check(prog,info.K,info.N,[]);
        if nv==1 && ~isempty(R)     % R >= 0 on the Legendre subspace
            try,    c.lminP = ds_pos_gal(R);    catch,  end
        end
    end
    for f = {'res','B','S','rel','lmaxX','lminP'},     row.(f{1}) = c.(f{1});  end
    if ~isempty(c.note),    row.note = ['check: ',c.note];  end
end
row.tchk = toc(t1);
% Verdict against the truth
if strcmp(exe,'stab')
    row.maxre = info.maxre;
    if row.certified && lam>tr.lamstar,         row.verdict = 'WRONG';
    elseif ~row.certified && lam<tr.lamstar,    row.verdict = 'miss';
    else,                                       row.verdict = 'ok';
    end
else
    row.gam = gam;  row.gap = gam/tr.gam - 1;   row.gain_lb = info.gain_lb;
    if row.certified && gam<tr.gam*(1-1e-6),    row.verdict = 'WRONG';
    elseif ~row.certified,                      row.verdict = 'miss';
    else,                                       row.verdict = 'ok';
    end
end
row.peakGB = ds_peak();
fprintf(['  [%s] %s %s lam/lam* %.4g ver %s: %s cert %d gate %d eta %.1e res %.1e B %.2e S %.2e rel %.1e ' ...
         'lmaxX %.2e lminP %.2e gap %.2e ndv %d, %.1f s (chk %.1f s) -> %s\n'], ...
        tag,exe,kind,row.ratio,ver,row.status,row.certified,row.gate,row.eta,row.res,row.B,row.S,row.rel, ...
        row.lmaxX,row.lminP,row.gap,row.ndv,row.t,row.tchk,row.verdict);
end

function lam = ds_pos_gal(P)
% least Rayleigh quotient of (P+P')/2 on the Legendre subspace of degree 24
Ps = 0.5*(P + P');
S = pie2piesim(piess(Ps,Ps));
M = pie_disc(S.T,24);   M = (M + M')/2;     lam = min(eig(M));
end
