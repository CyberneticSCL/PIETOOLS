function [prog,info] = PIETOOLS_positivity(P,settings,ep)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% [PROG,INFO] = PIETOOLS_POSITIVITY(P,SETTINGS,EP) tests whether the PI
% operator P on X = L_2^{m_1}[s^1] x ... x L_2^{m_M}[s^M] (an empty s^k is
% R^{m_k}; any number of spatial variables) satisfies
%
%       <x, P x> >= EP*||x||^2      for all x in X,
%
% by the LPI, posed on 'dopvar' operators and solved as an SDP,
%
%       (P + P')/2 - EP*I = Pop,    Pop = sum_c Z_c'*(g_c*Q_c)*Z_c,
%                                   Q_c >= 0,
%
% with Z_c columns of multiplier and integral operators whose degrees are
% read from the support of P, g_c >= 0 weights on the domain and Q_c Gram
% matrices. The quadratic form of P is that of its self-adjoint
% part (P + P')/2, so P need not be self-adjoint. A feasible SDP whose
% solved Pop matches (P + P')/2 - EP*I (info.res) certifies the
% inequality; the status of the solver alone does not. An infeasible SDP
% decides nothing, since the degrees of Z_c bound the operators Pop can
% represent. While the solver returns UNKNOWN or INFEASIBLE, the program is
% rebuilt with the weight degree of Pop raised by one, up to
% settings.sop.max_raise times.
%
% With settings.sop.witness and P in at most one spatial variable, the
% executive also computes lam, the smallest eigenvalue of the self-adjoint
% part of the Galerkin matrix of P in the orthonormal Legendre basis of
% degree settings.sop.N_cheb. lam is the least Rayleigh quotient
% <x,Px>/||x||^2 over that subspace of X, so lam < EP shows that the
% inequality fails; the degree is then not raised.
%
% When the domain of P is not the unit box, the LPI is posed on U*P*U', U
% the unitary change of variables onto [0,1]^n, since a monomial basis on
% a box away from the origin is ill-conditioned; the certificate is mapped
% back by U'. Each certificate is checked a posteriori (info.res, info.B),
% on the unit box when P is rescaled, where the SDP is solved; U unitary
% makes the bound B the same for P. A certificate posed at EP that proves
% only EP - B, B above 1e-6 max(1,S), is solved once more with the MOSEK
% feasibility and gap tolerances at 1e-10 (info.tight), and, if still
% short, once more at EP + 2B, whose certificate counts when its margin
% reaches EP - 1e-6 max(1,S).
%
% INPUT
% - P:        'opvar' object with the same spaces on both sides, the
%             operator to test;
% - settings: (optional) 'struct' of LPI settings:
%               lpi.ineq  the degrees of Pop;
%               sos_opts  solver options;
%               sop       the options of the executives, of which max_raise,
%                         keepdual, witness, N_cheb and verbose are read.
%                         sop.margin is not read: it would certify the
%                         perturbed P + margin*e_D >= 0.
%             Default: the 'light' tier;
% - ep:       (optional) double >= 0, the margin EP. Default 0 (P >= 0).
%
% OUTPUT
% - prog:     'struct', the solved LPI program (on the unit box when P is
%             rescaled);
% - info:     'struct' with fields
%               status       char: 'optimal', 'inaccurate', 'infeasible',
%                            'unbounded', 'unknown' or 'residual' (cuADMM,
%                            which decides no feasibility: never certified);
%               certified    logical, true when status is 'optimal' or
%                            'inaccurate', res <= 1e-6 and margin >= EP -
%                            1e-6 max(1,S): then, with Pop >= 0, <x,Px>
%                            >= (EP - 1e-6 max(1,S))||x||^2;
%               ep_posed     double, the margin of the LPI solved last
%                            (EP, or EP + 2B in the second solve);
%               res          double, the largest |coefficient| of
%                            Pe - Pop over max(1, that of Pe), Pe =
%                            (P+P')/2 - ep_posed*I and Pop the solved
%                            certificate, both on the unit box when P is
%                            rescaled (NaN when not computed);
%               B, S         double, bounds on the operator norms of
%                            Pe - Pop, plus the rounding of the change of
%                            variables when P is rescaled, and of
%                            (P+P')/2 - EP*I (NaN when not computed): in
%                            at most one variable from the kernels, in
%                            more from the parameters of the blocks; the
%                            sup of a multiplier is taken on a grid;
%               margin       double, ep_posed - B: with Pop >= 0, <x,Px>
%                            >= margin*||x||^2 (NaN when B is NaN);
%               tight        logical, the LPI solved last used the MOSEK
%                            tolerances 1e-10;
%               refuted      logical, lam < EP beyond rounding: the
%                            inequality fails;
%               lam          double, the least Rayleigh quotient of the
%                            witness (NaN when not computed);
%               ep           double, the margin EP;
%               selfadjoint  logical, P == P' within the coefficient
%                            tolerance of EQ (1e-14);
%               Pop          'opvar' object, the solved certificate on
%                            the domain of P ([] when not certified);
%               dw, hist, slack, degrees, terms, shape, dual, dual_norm1
%                            the last raise and the loop history, the
%                            slack mode, the degrees and terms of Pop, the
%                            size of the SDP, and the dual kernel of the
%                            constraint with its 1-norm.
%
% For support, contact M. Peet, Arizona State University at mpeet@asu.edu

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - PIETOOLS_positivity
%
% Copyright (C) 2026 PIETOOLS Team
%
% This program is free software; you can redistribute it and/or modify
% it under the terms of the GNU General Public License as published by
% the Free Software Foundation; either version 2 of the License, or
% (at your option) any later version.
%
% This program is distributed in the hope that it will be useful,
% but WITHOUT ANY WARRANTY; without even the implied warranty of
% MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
% GNU General Public License for more details.
%
% You should have received a copy of the GNU General Public License
% along with this program; if not, write to the Free Software
% Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA  02111-1307  USA
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% If you modify this code, document all changes carefully and include date
% authorship, and a brief description of modifications
%
% Initial coding MMP, 12/02/2026

% Default settings and margin; complete the options of the executives
if nargin<2 || isempty(settings),   settings = lpisettings('light');    end
if nargin<3 || isempty(ep),         ep = 0;     end
label = 'positivity';
st = exec_sop_settings(settings);
% P a fixed operator from a space to itself; EP a nonnegative number. A
% 'dopvar' is not an 'opvar': its inequality belongs in a program (LPI_INEQ)
if ~isa(P,'opvar')
    error('PIETOOLS_positivity:class',"P should be an 'opvar' object; got '%s'.",class(P));
end
if ~isequal(P.space_out,P.space_in) || ~isequal(P.dim_out(:),P.dim_in(:))
    error('PIETOOLS_positivity:square','P should have the same spaces on both sides.');
end
if ~(isnumeric(ep) && isscalar(ep) && isreal(ep) && ep>=0)
    error('PIETOOLS_positivity:ep','EP should be a nonnegative real number.');
end
nv = numel(P.vars);
% The raise count of this dimension: a per-dimension vector (1, 2, 3 or
% more variables) reduced to its entry
mr = st.sop.max_raise;  st.sop.max_raise = mr(min(max(nv,1),end));
% The LPI is posed on the unit box: a monomial basis on a box away from
% the origin is ill-conditioned. U*P*U', U unitary (RESCALE_DOM), has the
% quadratic form of P; its certificate is checked there and mapped back
unit = repmat([0 1],nv,1);
resc = nv>0 && ~isequal(P.dom,unit);
Peu = [];       % Pe as posed (on the unit box when rescaled), read by ASSEMBLE

% The self-adjoint part, whose quadratic form is that of P, less EP*I.
% LPI_INEQ imposes one block of each adjoint pair, so it needs it
sa = (P == P');
Ps = P;     if ~sa,     Ps = 0.5*(P + P');     end
Pe = Ps;    if ep>0,    Pe = Ps - ep*eye_opvar(P);     end

% Witness, before the solve: a refuted inequality has no certificate at
% any degree, so the degree is not raised
lam = NaN;  refuted = false;
if st.sop.witness && nv<=1
    try
        Kw = pie2piesim(piess(Ps,Ps));  % the kernels of Ps, as PIE_DISC reads them
        M = pie_disc(Kw.T,st.sop.N_cheb);
        M = (M + M')/2;
        lam = min(eig(M));
        % Exact quadrature for polynomial kernels: only rounding remains
        refuted = lam < ep - 1e-10*max(1,norm(M));
    catch ME
        if st.sop.verbose,  fprintf('  [%s] witness not computed: %s\n',label,ME.message);  end
    end
end
if refuted,     st.sop.max_raise = 0;   end

% The tolerance of a certificate, 1e-6 max(1,S0), S0 a bound on the
% operator norm of Pe (OPNORM_BOUND in at most one variable, else ND_BOUND)
S0 = NaN;
try
    if nv<=1,   S0 = opnorm_bound(Pe);  else,   S0 = nd_bound(Pe);  end
catch
end
tol = 1e-6*max(1,S0);

% Build, solve and check at EP (ATTEMPT)
tight = false;      % MOSEK tolerances tightened, read by ATTEMPT
[prog,aux,info] = attempt(ep);
% A certificate refused for its residual B can owe it to the tolerances of
% the solver, not to the degrees: with MOSEK, solve once more with the
% feasibility and gap tolerances at 1e-10 (or the tighter tolerance
% given), unless the witness refutes EP; the solves that follow keep it
slv = '';   if isfield(st.sos_opts,'solver'),  slv = st.sos_opts.solver;  end
msk = strcmpi(slv,'mosek') || (isempty(slv) && ~isempty(which('mosekopt')));
if ~info.certified && ~refuted && info.res<=1e-6 && isfinite(info.B) && info.B>0 && msk
    tight = true;
    for f = {'MSK_DPAR_INTPNT_CO_TOL_PFEAS','MSK_DPAR_INTPNT_CO_TOL_DFEAS','MSK_DPAR_INTPNT_CO_TOL_REL_GAP'}
        tv = 1e-10;
        if isfield(st.sos_opts,'params') && isfield(st.sos_opts.params,f{1}),  tv = min(tv,st.sos_opts.params.(f{1}));  end
        st.sos_opts.params.(f{1}) = tv;
    end
    [prog2,aux2,info2] = attempt(ep);
    if info2.certified || (info2.res<=1e-6 && info2.B<info.B)
        prog = prog2;   aux = aux2;     info = info2;
    end
end
% A certificate whose residual B exceeds the tolerance proves only EP - B.
% Pose once more at EP + 2B: its certificate counts when its margin
% EP + 2B - B' reaches EP - tol. Skipped when the witness refutes EP + 2B.
if ~info.certified && info.res<=1e-6 && isfinite(info.B) && info.B>0
    epp = ep + 2*info.B;
    if isnan(lam) || lam>=epp
        [prog2,aux2,info2] = attempt(epp);
        if info2.certified,     prog = prog2;   aux = aux2;     info = info2;   end
    end
end
% The output struct: the witness, the margin and self-adjointness; a
% warning when the SDP certifies an inequality the witness refutes
cl = aux.classify;
info.refuted = refuted;     info.lam = lam;
info.ep = ep;               info.selfadjoint = sa;
if info.certified && refuted
    warning('PIETOOLS_positivity:conflict',['The SDP is %s but the witness refutes the ' ...
            'inequality (lam = %.3g < EP = %g): check the residual info.hist.eta.'],cl.status,lam,ep);
end
if st.sop.verbose
    fprintf(['  [%s] %s: <x,Px> >= %g*||x||^2 certified: %d (posed at %g, residual %.1e, margin %.6g);' ...
             ' refuted: %d (least Rayleigh quotient %.6g)\n'],label,cl.status,ep,info.certified, ...
            info.ep_posed,info.res,info.margin,refuted,lam);
end

    function [prog,aux,inr] = attempt(epp)
        % [PROG,AUX,INR] = ATTEMPT(EPP) poses Ps - EPP*I >= 0, solves it in
        % the degree loop and checks the certificate a posteriori.
        % INPUT  epp:   double, the margin posed.
        % OUTPUT prog, aux: as LPI_SOLVE_LOOP;
        %        inr:   the output of EXEC_INFO with ep_posed (EPP), res, B,
        %               S (S0), margin (EPP - B), Pop and certified.
        % The solver status alone is not a certificate: the solver can
        % return 'optimal' at a point with SDP residual eta = 1. So:
        % - res, the largest |coefficient| of Pe - Pop over max(1, that of
        %   Pe), must be <= 1e-6;
        % - res misses cancellation in an ill-conditioned monomial basis.
        %   With B >= ||Pe - Pop||, Pop >= 0 gives
        %   <x,Px> >= (EPP - B)||x||^2, so the margin EPP - B must reach
        %   EP - tol.
        % Both are taken where the SDP was solved: on the unit box when P is
        % rescaled (the binomial map back to a box away from the origin
        % inflates coefficients), with Bmap, the rounding of the change of
        % variables, added to B.
        % Pe at EPP, on the unit box when rescaled; build and solve
        Pe = Ps;    if epp>0,   Pe = Ps - epp*eye_opvar(P);     end
        Peu = Pe;   Bmap = 0;
        if resc,    [Peu,Bmap] = rescale_dom(Pe,unit);  end
        [prog,aux] = lpi_solve_loop(@assemble,st,label);
        inr = exec_info(prog,aux,st,label);
        inr.ep_posed = epp;     inr.res = NaN;  inr.B = NaN;    inr.S = S0;
        inr.margin = NaN;       inr.Pop = [];   inr.tight = tight;
        ok = inr.certified;     Psol = [];
        % The check of a solved certificate: res, B and the margin
        if ok
            try
                Psol = getsol_lpivar(prog,aux.Pop);
                inr.res = coef_max(Peu - Psol)/max(1,coef_max(Peu));
                if nv<=1,   inr.B = opnorm_bound(Peu - Psol) + Bmap;
                else,       inr.B = nd_bound(Peu - Psol) + Bmap;    end
                inr.margin = epp - inr.B;
                if resc     % the certificate on the domain of P
                    [~,iv] = ismember(Psol.vars,P.vars);    Psol = rescale_dom(Psol,P.dom(iv,:));
                end
            catch ME
                inr.res = NaN;  inr.margin = NaN;
                if st.sop.verbose,  fprintf('  [%s] certificate check: %s\n',label,ME.message);  end
            end
        end
        ok = ok && inr.res<=1e-6 && inr.margin>=ep-tol;     % NaN: not certified
        inr.certified = ok;
        if ok,  inr.Pop = Psol;     end
    end

    function [prog,aux] = assemble(dw)
        % [PROG,AUX] = ASSEMBLE(DW) builds the LPI Pe >= 0 with the weight
        % degree of Pop raised by DW over that of the tier.
        % INPUT  dw:    nonnegative integer, the raise of this pass.
        % OUTPUT prog:  'struct', the LPI program;
        %        aux:   'struct' with fields obj ([]: a feasibility LPI),
        %               Pop ('dopvar', the certificate) and li (its info).
        % New program on the variables and domain of Peu (the unit box
        % when P is rescaled); record the equality rows when the dual is
        % kept
        prog = lpiprogram(Peu.vars(:),[],Peu.dom,st);
        if st.sop.keepdual,     prog.sopeq = {};    end
        % Pass 0 takes the degrees of the tier. A raise adds to its weight
        % degree with its floor kept: LPI_INEQ sets wmin to 0 when dw is
        % given alone
        o = struct();
        if dw>0
            tier = prog.settings.lpi.ineq;
            pick = @(v) v(min(max(nv,1),end));
            o.dw = pick(tier.dw) + dw;      o.wmin = pick(tier.wmin);
        end
        [prog,Pop,li] = lpi_ineq(prog,Peu,o);
        aux = struct('obj',[],'Pop',Pop,'li',li);
    end
end

function m = coef_max(D)
% M = COEF_MAX(D) the largest |coefficient| of the 'opvar' object D over
% the parameters of its 'sopvar' blocks.
% INPUT  D: 'opvar' object.
% OUTPUT m: double >= 0.
m = 0;
for k = 1:numel(D.C)
    B = D.C{k};
    if isa(B,'sopvar')
        for t = 1:numel(B.params)
            if ~isempty(B.params{t}),   m = max(m,full(max(abs(B.params{t}(:)))));     end
        end
    elseif isnumeric(B) && ~isempty(B)
        m = max(m,full(max(abs(B(:)))));
    end
end
end

function B = opnorm_bound(E)
% B = OPNORM_BOUND(E) an upper bound on the operator norm of the 'opvar'
% object E in at most one spatial variable, from its kernels (PIE2PIESIM):
%   ||P|| + ||Q1||_L2 + ||Q2||_L2 + sup_s ||R0(s)|| + ||R1||_HS + ||R2||_HS,
% the triangle inequality over the blocks; a multiplier has the norm of
% its sup (taken on 2001 points), an integral operator at most its
% Hilbert-Schmidt norm (Gauss-Legendre on 40 nodes per variable, over the
% whole square: a bound for the triangles of R1 and R2).
% INPUT  E: 'opvar' object in at most one spatial variable.
% OUTPUT B: double, the bound.
% The kernels of E; the matrix block
K = pie2piesim(piess(E,E));     K = K.T;
B = norm(full(double(K.P)));
if K.dim(2,1)==0 && K.dim(2,2)==0,  return,     end
nm = {K.var1.varname{1}, K.var2.varname{1}};    a = K.I(1);     b = K.I(2);
[x,w] = gauss_nodes(40,a,b);
% Couplings with R^q: L2 norms
for Q = {K.Q1, K.Q2}
    V = pev(Q{1},nm,[x, x]);
    if ~isempty(V),     B = B + sqrt(sum(w.*squeeze(sum(sum(V.^2,1),2))));  end
end
% Multiplier: sup of the spectral norm
V = pev(K.R.R0,nm,repmat(linspace(a,b,2001)',1,2));
m = 0;  for i = 1:size(V,3),    m = max(m,norm(V(:,:,i)));  end
B = B + m;
% Kernels: Hilbert-Schmidt norms over the square
[S1,S2] = ndgrid(x,x);  W = w*w';
for R = {K.R.R1, K.R.R2}
    V = pev(R{1},nm,[S1(:),S2(:)]);
    if ~isempty(V),     B = B + sqrt(sum(W(:).*squeeze(sum(sum(V.^2,1),2))));  end
end
end

function V = pev(M,nm,X)
% V = PEV(M,NM,X) evaluates a polynomial matrix at points: V(:,:,i) = the
% polynomial (or double) matrix M at the point X(i,:), the columns of X
% the values of the variables NM; [] for an empty M.
% INPUT  M:  'polynomial' or double r x c matrix; nm: 1 x 2 cellstr, the
%            variable names; X: n x 2 double, the points.
% OUTPUT V:  r x c x n double, or [].
if isempty(M),  V = [];     return,     end
n = size(X,1);
if isnumeric(M),    V = repmat(full(M),1,1,n);  return,     end
M = polynomial(M);  r = M.matdim(1);    c = M.matdim(2);
[tf,loc] = ismember(M.varname,nm);
if ~all(tf),    error('opnorm_bound:var','A kernel depends on a variable other than %s, %s.',nm{1},nm{2});  end
% The monomials at the points, times the coefficients
D = full(M.degmat);     C = full(M.coefficient);
mon = ones(n,size(D,1));
for t = 1:size(D,1)
    for j = 1:numel(loc),   mon(:,t) = mon(:,t).*X(:,loc(j)).^D(t,j);   end
end
V = reshape((mon*C).',r,c,n);
end

function [x,w] = gauss_nodes(n,a,b)
% [X,W] = GAUSS_NODES(N,A,B) the Gauss-Legendre nodes and weights on
% [a,b] (Golub-Welsch), columns.
% INPUT  n: positive integer, the number of nodes; a, b: double, the
%           interval.
% OUTPUT x, w: n x 1 double, the nodes and the weights.
% The eigenvalues of the Jacobi matrix on [-1,1], mapped onto [a,b]
k = 1:n-1;  be = k./sqrt(4*k.^2-1);
[Q,D] = eig(diag(be,1)+diag(be,-1));
[x,i] = sort(diag(D));  w = 2*Q(1,i).^2;
x = (b-a)/2*x + (a+b)/2;    w = (b-a)/2*w(:);
end

function B = nd_bound(E)
% B = ND_BOUND(E) an upper bound on the operator norm of the 'opvar'
% object E in any number of spatial variables, from the parameters of its
% 'sopvar' blocks: the sum over the blocks and their parameter cells of
% sup_t ||K_t||, t the shared variables in which the cell is a multiplier
% and K_t the integral operator in the others (E is a direct integral over
% t, so ||K|| <= sup_t ||K_t||). ||K_t|| is at most its Hilbert-Schmidt
% norm over the whole boxes (a bound for the triangles of the integral
% directions), by Gauss-Legendre with deg+2 nodes per variable (exact for
% the polynomial |k|^2); a cell without integrals has the spectral norm of
% its kernel. The sup over t is taken on a uniform grid of 401, 101^2 or
% 31^3 points (sampled, as the multiplier of OPNORM_BOUND). The kernel is
% evaluated from the Kronecker monomial bases ZL, ZR of the block, first
% variable slowest, without forming its polynomial.
% INPUT  E: 'opvar' object.
% OUTPUT B: double, the bound.
B = 0;
ns = [401 101 31];
for k = 1:numel(E.C)
    Bk = E.C{k};
    if ~isa(Bk,'sopvar'),   continue,   end     % [] is a zero block
    vout = reshape(Bk.vars.out,1,[]);   vin = reshape(Bk.vars.in,1,[]);
    S3 = intersect(vin,vout);   n3 = numel(S3);
    q = Bk.dims(1);     p = Bk.dims(2);
    nZL = prod(cellfun(@numel,Bk.ZL));     nZR = prod(cellfun(@numel,Bk.ZR));
    for t = 1:numel(Bk.params)
        Ct = Bk.params{t};
        if isempty(Ct) || nnz(Ct)==0,   continue,   end
        gam = ones(1,n3);   if n3>0,    gam = gamma_of_cell(t,n3);  end
        mlt = S3(gam==1);   nm = numel(mlt);
        % Grid of the multiplier variables, one row per point t
        Tg = zeros(1,0);
        if nm>0
            gs = cell(1,nm);
            for d = 1:nm
                r = Bk.dom.out(strcmp(vout,mlt{d}),:);  gs{d} = linspace(r(1),r(2),ns(min(nm,3)));
            end
            G = cell(1,nm);     [G{:}] = ndgrid(gs{:});
            Tg = cell2mat(cellfun(@(g) g(:),G,'UniformOutput',false));
        end
        % Per variable: Gauss nodes, weights and Vandermonde matrix, or the
        % index of its multiplier variable in Tg
        [VL,wL,iL] = side(Bk.ZL,vout,Bk.dom.out,mlt);
        [VR,wR,iR] = side(Bk.ZR,vin,Bk.dom.in,mlt);
        if all(iL>0) && all(iR>0)
            % No integral: the spectral norm of the q x p kernel at each t
            ZLt = rows_kron(Bk.ZL,Tg,iL);   ZRt = rows_kron(Bk.ZR,Tg,iR);
            Kt = zeros(size(Tg,1),q,p);
            for i = 1:q
                for j = 1:p
                    Cij = Ct((i-1)*nZL+(1:nZL),(j-1)*nZR+(1:nZR));
                    Kt(:,i,j) = sum(ZLt.*(ZRt*Cij.'),2);
                end
            end
            % The largest norm over the points: |K| for a scalar kernel
            if q*p==1
                m = max(abs(Kt));
            else
                m = 0;  for it = 1:size(Kt,1),  m = max(m,norm(reshape(Kt(it,:,:),q,p)));  end
            end
            B = B + m;
            continue
        end
        % With integrals: the Hilbert-Schmidt norm at each t, from the
        % square roots of the tensor quadrature weights of each side
        wo = 1;     for j = 1:numel(wL),    wo = kron(wo,wL{j});    end
        wi = 1;     for j = 1:numel(wR),    wi = kron(wi,wR{j});    end
        so = sqrt(wo(:));   si = sqrt(wi(:)).';
        m = 0;
        for it = 1:max(size(Tg,1),1)
            % The bases of both sides at the nodes and at the point t
            ZL = 1;     for j = 1:numel(VL),    ZL = kron(ZL,var_factor(VL{j},iL(j),Bk.ZL{j},Tg,it));  end
            ZR = 1;     for j = 1:numel(VR),    ZR = kron(ZR,var_factor(VR{j},iR(j),Bk.ZR{j},Tg,it));  end
            % The weighted squared kernel entries, summed over the q x p
            % matrix entries
            hs = 0;
            for i = 1:q
                for j = 1:p
                    Kij = ZL*Ct((i-1)*nZL+(1:nZL),(j-1)*nZR+(1:nZR))*ZR.';
                    hs = hs + sum(sum((so.*Kij.*si).^2));
                end
            end
            m = max(m,sqrt(hs));
        end
        B = B + m;
    end
end
end

function [V,w,idx] = side(Z,vars,dom,mlt)
% [V,W,IDX] = SIDE(Z,VARS,DOM,MLT) per variable of one side of a block:
% the Vandermonde matrix V{j} of its exponents Z{j} at Gauss-Legendre
% nodes (deg+2) with weights w{j}, or, for a multiplier variable, idx(j)
% its column in the grid of MLT.
% INPUT  Z:    1 x n cell of exponent columns (ZL or ZR of the block);
%        vars: 1 x n cellstr, the variables of that side; dom: n x 2
%              double, their intervals; mlt: cellstr, the multiplier
%              variables of the cell.
% OUTPUT V, w: 1 x n cells (V{j} empty and w{j} = 1 for a multiplier
%              variable); idx: 1 x n double, 0 for an integral variable.
n = numel(vars);    V = cell(1,n);  w = cell(1,n);  idx = zeros(1,n);
for j = 1:n
    d = find(strcmp(mlt,vars{j}),1);
    if ~isempty(d),     idx(j) = d;     w{j} = 1;   continue,   end
    z = full(Z{j}(:));  [x,wj] = gauss_nodes(max(z)+2,dom(j,1),dom(j,2));
    V{j} = x.^(z.');    w{j} = wj;
end
end

function F = var_factor(V,id,Zj,Tg,it)
% F = VAR_FACTOR(V,ID,ZJ,TG,IT) the factor of one variable at grid point
% IT: its Vandermonde matrix, or the row of its multiplier variable at the
% point.
% INPUT  V: double, the Vandermonde matrix of SIDE; id: double, the column
%        of the variable in Tg (0: an integral variable); Zj: double
%        column, its exponents; Tg: double, the grid; it: the row of Tg.
% OUTPUT F: double matrix (nodes x exponents) or row (1 x exponents).
if id==0,   F = V;  else,   F = Tg(it,id).^full(Zj(:).');   end
end

function Z = rows_kron(Zc,Tg,idx)
% Z = ROWS_KRON(ZC,TG,IDX) row r: the Kronecker monomial basis of
% exponents Zc (first variable slowest) at the multiplier point Tg(r,:),
% variable j at column idx(j).
% INPUT  Zc: cell of exponent columns; Tg: double, one point per row; idx:
%        double, the column of each variable in Tg.
% OUTPUT Z:  size(Tg,1) x prod(numel(Zc{j})) double.
Z = ones(size(Tg,1),1);
for j = 1:numel(Zc)
    Vj = Tg(:,idx(j)).^full(Zc{j}(:).');
    Z = reshape(reshape(Vj,size(Z,1),numel(Zc{j}),1).*reshape(Z,size(Z,1),1,[]),size(Z,1),[]);
end
end

function [E,err] = rescale_dom(E,dnew)
% [E,ERR] = RESCALE_DOM(E,DNEW) the 'opvar' object U*E*U', U the unitary map
% from L2 of the domain E.dom to L2 of DNEW (nv x 2, row k for E.vars{k}),
% (Ux)(xi) = prod_k sqrt(b_k) x(a_k + b_k xi_k), s_k = a_k + b_k xi_k the
% increasing affine map of DNEW onto E.dom: U*E*U' has the quadratic form
% of E. In the kernel of each parameter cell s_k becomes a_k + b_k xi_k (a
% triangular map of each Kronecker factor of ZL and ZR, MONO_MAP), with a
% factor b_k per integral direction (dt = b_k d eta) and sqrt(b_k) per
% variable of one side only; a multiplier direction has none.
% For DNEW the unit box, ERR bounds the operator norm of the rounding of
% the new coefficients: per cell, gamma_n f sum_rc |C_rc| wL(r) wR(c), w
% the row sums of |T| ((|a|+|b|)^e per variable), gamma_n = n*eps the
% bound of a computed product of three matrices with inner dimensions
% summing to n (64 added for the entries of T), since a kernel is at most
% the sum of its |coefficients| on the unit box (monomials <= 1).
% INPUT  E:    'opvar' object; dnew: nv x 2 double, the new intervals.
% OUTPUT E:    'opvar' object on DNEW; err: double, the rounding bound.
% The increasing affine map s = a + b xi of DNEW onto E.dom
vars = E.vars;  dold = E.dom;
b = (dold(:,2)-dold(:,1))./(dnew(:,2)-dnew(:,1));   a = dold(:,1) - b.*dnew(:,1);
% Each block with a spatial variable: its bases mapped, its parameter
% cells scaled, the rounding bound accumulated
Cn = E.C;   err = 0;
for k = 1:numel(Cn)
    Bk = Cn{k};
    if ~isa(Bk,'sopvar') || (isempty(Bk.vars.in) && isempty(Bk.vars.out)),     continue,   end
    vin = reshape(Bk.vars.in,1,[]);     vout = reshape(Bk.vars.out,1,[]);
    [~,io] = ismember(vout,vars);       [~,ii] = ismember(vin,vars);
    % The coefficient maps of the output and input bases; the factor of
    % the variables of one side only
    [TL,ZL] = mono_map(Bk.ZL,a(io),b(io));
    [TR,ZR] = mono_map(Bk.ZR,a(ii),b(ii));
    S3 = intersect(vin,vout);   n3 = numel(S3);
    f1 = prod(sqrt(b(ismember(vars,setxor(vin,vout)))));
    % The row sums of |TL| and |TR| per matrix row and column, and gamma_n
    q = Bk.dims(1);     p = Bk.dims(2);
    wL = kron(ones(q,1),sum(abs(TL),2));    wR = kron(ones(p,1),sum(abs(TR),2));
    gn = (size(TL,1) + size(TR,1) + 64)*eps;
    prm = Bk.params;
    for t = 1:numel(prm)
        C = prm{t};
        % A zero cell gets the size of the new bases (SOPVAR2SDOPVAR reads
        % every cell as a coefficient vector of that size)
        if isempty(C) || nnz(C)==0,     prm{t} = sparse(q*size(TL,2),p*size(TR,2));     continue,   end
        gam = ones(1,n3);   if n3>0,    gam = gamma_of_cell(t,n3);  end
        fi = prod(b(ismember(vars,S3(gam>1))));
        prm{t} = (f1*fi)*(kron(speye(q),TL.')*sparse(C)*kron(speye(p),TR));
        err = err + gn*f1*fi*(wL.'*abs(sparse(C))*wR);
    end
    % The block on the new intervals
    dom = struct('in',dnew(ii,:),'out',dnew(io,:));
    Cn{k} = sopvar(prm,Bk.vars,ZL,ZR,dom,Bk.dims);
end
% The container on DNEW
meta = metadata(E);     meta.dom = dnew;
E = opvar(Cn,meta);
end

function [T,Zn] = mono_map(Z,a,b)
% [T,ZN] = MONO_MAP(Z,A,B) for the Kronecker monomial basis of exponents Z
% (cell, one column per variable, first variable slowest):
% with s_j = a_j + b_j xi_j, Z(s) = T*ZN(xi), ZN{j} = (0:max(Z{j}))' and
% T = kron_j T_j, T_j(i,m+1) = nchoosek(e_i,m) a_j^(e_i-m) b_j^m (binomial
% expansion of s_j^e_i).
% INPUT  Z:    cell of exponent columns; a, b: double vectors, one entry
%              per variable.
% OUTPUT T:    double matrix, the map of the coefficients;
%        Zn:   cell, the full exponent columns of the new basis.
% Per variable: the full exponent column 0..max and the binomial map T_j,
% composed by Kronecker products
T = 1;  Zn = Z;
for j = 1:numel(Z)
    e = full(Z{j}(:));  d = max([e;0]);     Zn{j} = (0:d)';
    Tj = zeros(numel(e),d+1);
    for i = 1:numel(e)
        m = 0:e(i);
        Tj(i,m+1) = arrayfun(@(mm) nchoosek(e(i),mm),m).*a(j).^(e(i)-m).*b(j).^m;
    end
    T = kron(T,Tj);
end
end
