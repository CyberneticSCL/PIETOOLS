function c = ds_check(prog,Xm,Nm,Pm,lmax)
% C = DS_CHECK(PROG,XM,NM,PM) the function-space residual of a solved
% operator inequality XM <= 0 imposed as -XM = NM, NM = sum Z'(gQ)Z the
% positive slack (LPI_INEQ): E = -X - N at the solution, with
%   res   max|coefficient of E| / max(1, max|coefficient of X|), the
%         coefficient residual;
%   B     a bound on the operator norm of E, S one on that of X
%         (OPNORM_BOUND in one variable, ND_BOUND in more; both evaluate the
%         stored monomial coefficients in double on the domain of PROG);
%   rel   B/S;
% and, in one variable, with LMAX the Legendre degree (default 24):
%   lmaxX the largest Rayleigh quotient of X on the orthonormal Legendre
%         subspace of degree LMAX (> 0: X <= 0 fails on that subspace);
%   lminP the least Rayleigh quotient of the positive operator PM (NaN when
%         PM is empty).
% With N >= 0 (the Gram matrices from the solver), <x,Xx> <= B ||x||^2.
% MMP, 12/03/2026.
if nargin<5 || isempty(lmax),   lmax = 24;  end
c = struct('res',NaN,'B',NaN,'S',NaN,'rel',NaN,'lmaxX',NaN,'lminP',NaN,'note','');
try
    X = getsol_lpivar(prog,Xm);     N = getsol_lpivar(prog,Nm);
    E = -X - N;
    nv = numel(X.vars);
    c.res = ds_pos('coef_max',E)/max(1,ds_pos('coef_max',X));
    if nv<=1,   c.B = ds_pos('opnorm_bound',E);     c.S = ds_pos('opnorm_bound',X);
    else,       c.B = ds_pos('nd_bound',E);         c.S = ds_pos('nd_bound',X);
    end
    c.rel = c.B/c.S;
    if nv==1
        c.lmaxX = -ds_gal1d(-X,lmax);
        if ~isempty(Pm),    c.lminP = ds_gal1d(getsol_lpivar(prog,Pm),lmax);    end
    end
catch ME
    c.note = ME.message;
end
end

function lam = ds_gal1d(P,N)
% the least Rayleigh quotient of (P+P')/2 on the orthonormal Legendre
% subspace of degree N (PIE_DISC), as pv_gal1d of positivity_1202
Ps = 0.5*(P + P');
S = pie2piesim(piess(Ps,Ps));
M = pie_disc(S.T,N);    M = (M + M')/2;     lam = min(eig(M));
end
