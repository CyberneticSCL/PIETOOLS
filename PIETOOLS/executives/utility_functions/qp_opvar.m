function [X,info] = qp_opvar(A,B,opts)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% [X,INFO] = QP_OPVAR(A,B[,OPTS]) solves the least squares problem
%
%   min_X || A X - B ||^2_L2     over X with every block a polynomial of
%                                degree <= deg in each spatial variable,
%
% for an 'opvar' A (M x N grid of 'sopvar' blocks) and an 'opvar' B (M x 1,
% blocks R -> L2, no input variables), as a quadratic program in the
% coefficients of X, which are the decision variables.
%
% Construction. Every block j of X is linear in its coefficient vector x_j,
%   X_j = Xh_j x_j,    Xh_j: R^{n_j} -> L2^{p_j}[s^j]  with params = I,
% a 'sopvar' on a monomial basis with degrees 0..deg in each variable
% (n_j = p_j*prod(deg+1), n_j = p_j on an R^p space). With the container Xh
% = blkdiag(Xh_j) the objective is
%   ||A X - B||^2 = x' H x - 2 f' x + c,
%   H = (A Xh)'(A Xh),   f = (A Xh)'B,   c = B'B,
% where A*Xh, (A Xh)'(A Xh), (A Xh)'B, B'B are formed by the container
% composition and the R^n -> R^n, R -> R^n, R -> R blocks of H, f, c are read
% off their parameters (H = Xh'(A'A)Xh, without forming A'A). The degree bound is the basis: a coefficient outside it is
% not a variable, which is the constraint "degree of X <= deg".
%
% INPUTS
% - A:     'opvar', M x N;
% - B:     'opvar', M x 1, no input variables (blocks R -> L2^{q_i}[s^i]);
% - opts:  (optional) struct with any of the fields
%   .deg      maximal degree in each spatial variable of X: a scalar (all
%             variables) or a vector with one entry per variable of A.vars;
%             or [] / 'auto' (default), the adaptive degree: the QP is solved
%             for deg = deg0, deg0+2, ..., degmax (same degree in every
%             variable) and stops at the first degree whose relative residual
%             ||A X - B||/||B|| is <= tol; if none reaches tol, the X of the
%             smallest residual is returned with the warning qp_opvar:tol;
%   .tol      target relative residual of the adaptive degree. Default 1e-3
%             (in the benchmark of getController/getObserver, 20 1-D cases,
%             a residual below 1e-3 always gave the closed-loop gain of the
%             exact gain; 1.5e-2 once gave an unstable closed loop);
%   .deg0     first degree of the adaptive degree. Default 2;
%   .degmax   last degree of the adaptive degree. Default 10 in one spatial
%             variable, 6 in several (the 'container' H loses accuracy
%             beyond these, see .assembly);
%   .basis    'legendre' (default), 'monomial' or 'chebyshev': the polynomials
%             whose coefficients are the unknowns, per variable and
%             degree 0..deg on the domain of the variable (Legendre
%             orthonormal in L2, Chebyshev of the first kind T_k). The
%             function X is the same set of polynomials in every case; only
%             the conditioning of H changes. H is still assembled through the
%             monomial arithmetic of sopvar, so a rounding error of about
%             1e-16*norm(S)^2 enters (S: monomial coefficients of the basis),
%             which grows quickly with the degree;
%   .assembly how H, f, c are formed: 'container' (default) from the
%             container products AXh = A*Xh, H = AXh'*AXh, f = AXh'*B, B'*B,
%             which carry the monomial coefficients of the basis through
%             sopvar mtimes; or 'apply' from A*phi_u, computed by applying A
%             for every basis function phi_u and integrated by Gauss-Legendre
%             quadrature, H being the Gram matrix of these functions
%             (positive semidefinite by construction). 'container' is faster
%             and, since A'*A is not formed, light on memory; 'apply' is slower
%             (one application of A per unknown and block) and needs L2 input
%             spaces, but its H stays accurate at high degree: through the
%             monomial coefficients of the basis the 'container' H loses
%             accuracy from degree 6 in 2-D (indefinite from degree 6 to 8,
%             1e4 to 1e11 negative eigenvalues at degrees 8 to 10), from about
%             degree 10 to 12 in 1-D. Measured, 2-D, 2 x 2 blocks, degrees 2 to
%             10 (36 to 484 unknowns): 'container' 0.7 to 3.5 s and 0.9 to 1.6 GB
%             of peak memory (1.9 to 121 s and 1.1 to 36 GB when H was formed as
%             Xh'*(A'*A)*Xh), 'apply' 11 to 309 s and 0.95 to 1.7 GB. Use
%             'container' up to degree 4 to 6 and 'apply' above;
%   .solver   'quadprog' (the one on the path: MATLAB's, or the MOSEK
%             toolbox's, whose options are set with mskoptimset; the MOSEK
%             case is untested), 'backslash' (the normal equations through
%             LSQMINNORM) or 'auto' (MATLAB's quadprog if that is the one on
%             the path, else backslash). The QP has no constraints, and
%             backslash was the more accurate of the two on the problems
%             tested (quadprog: 1e-6 to 1e-4 against 1e-10 for the error in
%             X on ill-conditioned H). Default 'backslash';
%   .lambda   Tikhonov term lambda*||x||^2 added to the objective, >= 0.
%             Default 0;
%   .verbose  print the sizes and the residual. Default false.
%   Unknown fields are an error.
%
% RECOMMENDATION (measured, 2-D, 2 x 2 blocks, deg 2 to 10; 1-D similar)
% - The residual ||A X - B||^2/||B||^2 of the returned X is about the same for
%   all bases up to degree 6, and at degree 10 it is at the 1e-9 level in all
%   three with 'container'. The choices differ in H and in the accuracy of x:
% - 'monomial': H is nearly singular already at degree 2 (cond 1e9, 1e19 to
%   1e21 from degree 6), whatever the assembly. Use only for deg <= 4.
% - 'chebyshev': no advantage over 'legendre'; its H is worse conditioned in L2
%   (cond 1e4 to 1e5) and it breaks down in the same way with 'container'.
% - 'legendre': H is well conditioned (cond about 5e3 in 2-D) if assembled
%   without monomial coefficients, i.e. with 'apply'.
% - So, deg <= 4 (6 in 2-D): 'legendre' with 'container' (fast, light, same
%   residual); higher degree, L2 input spaces: 'legendre' with 'apply'
%   (H positive definite, most accurate, but 10 to 300 s in 2-D); take the
%   residual from info.resq and the coefficients from info.x, since the
%   monomial coefficients of the returned X lose accuracy beyond degree 8 to 10.
%   For an R^p input space only 'container' is available, so keep deg low.
%
% OUTPUTS
% - X:     'opvar', N x 1, blocks R -> L2^{p_j}[s^j] on the monomial basis
%          of degrees 0..deg, the minimizer;
% - info:  struct with fields
%   .n        number of coefficients (decision variables),
%   .obj      x'Hx - 2f'x + c = ||A X - B||^2 (cancellation limits it to
%             about 1e-16*c, so a relative residual below 1e-8 is noise),
%   .relres   sqrt(max(obj,0)/c) = ||A X - B||/||B||,
%   .resq     ||A X - B||/||B|| from the quadrature samples, assembly 'apply'
%             only (NaN otherwise): a sum of squares of samples, so unlike
%             .relres it has no cancellation floor, and it is the residual of
%             the coefficients x, not of the stored monomial form of X;
%   .x        the minimizer's coefficients in the chosen basis (the unknowns).
%             For large degrees they can be huge (1e13 and more) and X, which
%             stores them as monomial coefficients, is then numerically useless
%             even when x is right: judge the fit by .resq;
%   .solver   the solver used,  .exitflag  its exit flag,
%   .cond     condition number of H (n <= 2000 only, else NaN);
%   .deg      the degree of the returned X; and, for the adaptive degree,
%   .degs, .relres_hist   the degrees tried and their residuals (.resq for
%             the assembly 'apply', else .relres).
%
% NOTES
% H is the Gram matrix of the monomials under A'A, Hilbert-like, so it is
% numerically singular for more than about 10 degrees per variable. The
% unknowns are scaled by sqrt(diag(H)) before the solve, and a nonzero lambda
% or the 'backslash' minimum norm solution regularizes the rest. The number
% of unknowns grows as prod(deg+1) per block, so the dense H limits N-D use.
%
% See also OPVAR/MTIMES, SOPVAR.
%
% For support, contact M. Peet, Arizona State University at mpeet@asu.edu

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - qp_opvar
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
% Initial coding AT - 10/26/2026
% DB 12/09/2026: Adaptive degree, the new default (deg [] or 'auto'): the
%   degrees deg0:2:degmax are tried until ||A X - B||/||B|| <= tol (options
%   tol, deg0, degmax); default basis 'legendre' (was 'monomial', deg 4);
%   info.deg, info.degs, info.relres_hist.

% Options: the defaults, then the given fields; an unknown field is an error
if nargin<3 || isempty(opts),  opts = struct();  end
o = struct('deg',[],'tol',1e-3,'deg0',2,'degmax',[],'basis','legendre','assembly','container','solver','backslash','lambda',0,'verbose',false);
for f = fieldnames(opts)'
    if ~isfield(o,f{1}),  error('qp_opvar:opts','Unknown option ''%s''.',f{1});  end
    if ~isempty(opts.(f{1})),  o.(f{1}) = opts.(f{1});  end
end
% The adaptive degree: solve at deg0, deg0+2, ..., degmax (one degree in every
% variable) and stop at the first residual <= tol, else keep the smallest
if isempty(o.deg) || (ischar(o.deg) && strcmpi(o.deg,'auto'))
    if ~isa(A,'opvar'),  error('A and B should be opvar objects.');  end
    degmax = o.degmax;
    if isempty(degmax),  if numel(A.vars)<=1,  degmax = 10;  else,  degmax = 6;  end,  end
    if o.deg0<0 || degmax<o.deg0,  error('qp_opvar:deg','Need 0 <= deg0 <= degmax.');  end
    degs = o.deg0:2:degmax;
    if degs(end)~=degmax,  degs(end+1) = degmax;  end
    oj = o;   oj.verbose = false;
    rr = nan(size(degs));   best = Inf;
    for k = 1:numel(degs)
        oj.deg = degs(k);
        [Xk,ik] = qp_opvar(A,B,oj);
        r = ik.resq;   if isnan(r),  r = ik.relres;  end
        rr(k) = r;
        if o.verbose,  fprintf('qp_opvar: deg %d, %d coefficients, ||AX-B||/||B|| = %.3e\n',degs(k),ik.n,r);  end
        if r<best,  best = r;   X = Xk;   info = ik;  end
        if r<=o.tol,  break;  end
    end
    info.degs = degs(1:k);   info.relres_hist = rr(1:k);
    if best>o.tol
        warning('qp_opvar:tol',['No degree up to %d reached the relative residual %.1e ' ...
            '(smallest %.2e at degree %d); that solution is returned. Raise ''degmax'', ' ...
            'or use the assembly ''apply'' or the method ''inv''.'],degmax,o.tol,best,info.deg);
    end
    return
end
if ~isnumeric(o.deg),  error('qp_opvar:deg','deg must be numeric, [] or ''auto''.');  end
% A and B: 'opvar' objects, B with one block column and the block rows of A
if ~isa(A,'opvar') || ~isa(B,'opvar')
    error('A and B should be opvar objects.')
end
if size(B,2,'block')~=1 || size(B,1,'block')~=size(A,1,'block')
    error('B must be an M x 1 opvar with M = size(A,1,''block'').')
end
% The Tikhonov weight, the solver, the assembly and the basis
if ~isscalar(o.lambda) || o.lambda<0,  error('lambda must be a scalar >= 0.');  end
solver = lower(o.solver);
if strcmp(solver,'auto')
    % The quadprog on the path may be the one of the MOSEK toolbox, which takes
    % 'mskoptimset' options, not 'optimoptions': detect it by its location, only
    % for the solver 'auto' (the solver 'quadprog' does it where it calls it).
    qp_file = which('quadprog');
    qp_is_mosek = ~isempty(qp_file) && contains(lower(qp_file),'mosek');
    % 'quadprog' of the Optimization Toolbox if it is the one on the path, else backslash
    if ~isempty(qp_file) && ~qp_is_mosek,  solver = 'quadprog';  else,  solver = 'backslash';  end
end
if ~any(strcmp(solver,{'quadprog','backslash'})),  error('qp_opvar:opts','Unknown solver ''%s''.',solver);  end
assembly = lower(o.assembly);
if ~any(strcmp(assembly,{'container','apply'})),  error('qp_opvar:opts','Unknown assembly ''%s''.',assembly);  end
basis = lower(o.basis);
if ~any(strcmp(basis,{'monomial','legendre','chebyshev'})),  error('qp_opvar:opts','Unknown basis ''%s''.',basis);  end
% The number of blocks of X and the degree bound per variable
N = size(A,2,'block');
nv = numel(A.vars);
deg = o.deg(:)';
if isscalar(deg),  deg = repmat(deg,1,nv);  end
if numel(deg)~=nv || any(deg<0) || any(deg~=round(deg))
    error('qp_opvar:deg','deg must be a nonnegative integer scalar, or one per variable of A.vars (%d).',nv);
end

% QP in the coefficients x of X: min x'Hx - 2f'x + c  (= ||A X - B||^2):
%   N                            number of blocks of X (columns of A)
%   nv                           number of spatial variables in A.vars
%   deg                          1 x nv maximal degree of X in each variable
%   mask                         1 x nv, the variables of block j of X (A.space_in(j,:))
%   p                            components of block j (A.dim_in(j))
%   vnames, dj                   names and maximal degrees of those variables
%   ZL                           monomial exponents 0..dj(k) of block j, per variable
%   nZ                           monomials per component, prod(dj+1) (1 on an R^p space)
%   nj                           N x 1 coefficients of block j, p*nZ
%   off, n                       offsets of the blocks in x, n = sum(nj) unknowns
%   S_k, Sj                      monomial coefficients of the basis functions of
%                                variable k, and kron(S_1,...,S_nv) for block j
%   Xh                           container, Xh_j: R^{nj} -> L2^p[s^j], params kron(I_p,Sj),
%                                so X_j = Xh_j x_j is linear in x_j
%   AXh                          A*Xh, container, blocks R^{nj} -> L2^{q_i}[s^i]
%   Hc, fc, cc                   AXh'*AXh (R^nj -> R^ni blocks), AXh'*B (R -> R^ni),
%                                B'*B (R -> R), as containers
%   H, f, c                      n x n matrix, n x 1 vector and scalar read off the
%                                parameters of Hc, fc, cc
%   s, Hy, fy, y                 scaling sqrt(diag(H)), scaled H and f, scaled unknowns
%                                y = x.*s (conditioning only)
%   x                            the minimizer, the coefficients of X
%   obj                          x'Hx - 2f'x + c, the squared residual ||A X - B||^2
%   Cx                           N x 1 cell of the blocks R -> L2 of X, params Sj*x_j

% ---- the linear parametrization: block j of X is Xh_j x_j, params = I
Ch = cell(N,N);   nj = zeros(N,1);
for j = 1:N
    mask = A.space_in(j,:);   p = A.dim_in(j);
    vnames = A.vars(mask);    dj = deg(mask);
    ZL = cell(1,numel(vnames));
    for k = 1:numel(vnames),  ZL{k} = (0:dj(k))';  end
    nZ = prod(dj+1);                                % 1 on an R^p space
    nj(j) = p*nZ;
    vs = struct('in',{{}},'out',{vnames(:)'});
    ds = struct('in',zeros(0,2),'out',A.dom(mask,:));
    % params = monomial coefficients of the basis functions: kron(I_p,S_1,...,S_nv),
    % first variable outermost as in the monomial index; = I for 'monomial'.
    Sj = 1;   vidx = find(mask);
    for k = 1:numel(vnames)
        if strcmp(basis,'monomial'),  Sk = speye(dj(k)+1);
        else,  Sk = basis_coef(dj(k),A.dom(vidx(k),:),basis);
        end
        Sj = kron(Sj,Sk);
    end
    Ch{j,j} = sopvar({kron(speye(p),sparse(Sj))},vs,ZL,{},ds,[p,nj(j)]);
end
Xh = opvar(Ch);

% ---- H = Xh'(A'A)Xh, f = Xh'(A'B), c = B'B
off = [0;cumsum(nj)];   n = off(end);
if strcmp(assembly,'apply')
    [H,f,c,Qs] = assemble_apply(A,B,Xh,nj,off);     % Gram matrix of A*phi_u by quadrature
else
    % H = (A Xh)'(A Xh), f = (A Xh)'B: A*Xh first, so that A'*A, with twice the
    % monomials of A, is never formed.
    AXh = A*Xh;
    Hc = AXh'*AXh;   fc = AXh'*B;   cc = B'*B;
    H = zeros(n);   f = zeros(n,1);
    % The blocks of H and f, and c, read off the parameters of the products
    for i = 1:N
        ri = off(i)+1:off(i+1);
        for j = 1:N
            blk = Hc.C{i,j};
            if ~isempty(blk),  H(ri,off(j)+1:off(j+1)) = full(blk.params{1});  end
        end
        blk = fc.C{i,1};
        if ~isempty(blk),  f(ri) = full(blk.params{1});  end
    end
    c = 0;   blk = cc.C{1,1};
    if ~isempty(blk),  c = full(blk.params{1});  end
end
% H symmetrized; Hraw without the Tikhonov term
H = (H+H')/2;
Hraw = H;
if o.lambda>0,  H = H + o.lambda*speye(n);  end

% ---- the QP, in the variables y = x.*s with s = sqrt(diag(H))
s = sqrt(diag(H));   s(s==0) = 1;
Hy = H./(s*s');   fy = f./s;   Hy = (Hy+Hy')/2;
exitflag = 0;
switch solver
    case 'quadprog'
        if ~exist('qp_is_mosek','var')      % not set by the solver 'auto': look at the quadprog on the path
            qp_is_mosek = contains(lower(which('quadprog')),'mosek');       
        end                                                                 
        if qp_is_mosek
            qo = mskoptimset('Display','off');   % MOSEK's quadprog: its own options, default tolerances
        else                                                                
            qo = optimoptions('quadprog','Display','off','OptimalityTolerance',1e-12,'StepTolerance',1e-14,'ConstraintTolerance',1e-12);
        end                                                                 
        [y,~,exitflag] = quadprog(2*Hy,-2*fy,[],[],[],[],[],[],[],qo);
    case 'backslash'
        y = lsqminnorm(Hy,fy); % Hy \ fy
end
% The coefficients x, the objective and the diagnostics
x = y./s;
obj = x'*H*x - 2*f'*x + c;
info = struct('n',n,'obj',obj,'relres',sqrt(max(obj,0)/max(c,eps)),'solver',solver,'exitflag',exitflag,'cond',NaN,'rank',NaN,'mineig',NaN,'nneg',NaN,'H',[],'f',[]);
if n<=2000,  info.H = Hraw;   info.f = f;  end      % Hraw: H before the lambda term
info.deg = max(deg);                                % the degree of X (DB, 12/09/2026)
info.x = x;                                         % the coefficients in the chosen basis (blocks at off, sizes nj)
info.resq = NaN;                                    % ||A X - B||/||B|| from the quadrature samples (assembly 'apply'):
if strcmp(assembly,'apply')                         % sum_i |W_i x - b_i|_w^2, no cancellation in x'Hx - 2f'x + c
    rr = 0;
    for i = 1:numel(Qs.W),  e = Qs.W{i}*x - Qs.b{i};   rr = rr + e'*(Qs.w{i}.*e);  end
    info.resq = sqrt(rr/max(c,eps));
end
if n<=2000                              % cond and numerical rank of H (singular values > n*eps*max)
    sv = svd(H);   info.cond = sv(1)/sv(end);   info.rank = nnz(sv>n*eps(sv(1)));
    ev = eig(H);   info.mineig = min(ev)/max(ev);   info.nneg = nnz(ev<-n*eps(max(ev)));   % H is PSD in exact arithmetic
end
if o.verbose
    fprintf('qp_opvar: %d coefficients, solver %s, ||AX-B||/||B|| = %.3e\n',n,solver,info.relres);
end

% ---- X from the coefficients: the same bases, params = x_j
Cx = cell(N,1);
for j = 1:N
    b = Xh.C{j,j};
    Cx{j} = sopvar({sparse(b.params{1}*x(off(j)+1:off(j+1)))},b.vars,b.ZL,{},b.dom,[b.dims(1),1]);
end
X = opvar(Cx);
end

function [H,f,c,Q] = assemble_apply(A,B,Xh,nj,off)
% H(u,v) = <A phi_u, A phi_v>, f(u) = <A phi_u, B>, c = <B,B> for the basis
% functions phi_u of X (the columns of Xh), with every A phi_u computed by
% applying the blocks of A to phi_u and the L2 inner products by
% Gauss-Legendre quadrature on the
% output space of each block row. H = W'*diag(weights)*W is a Gram matrix of
% sampled functions, so it is positive semidefinite whatever the basis, and no
% product of the monomial coefficients of the basis enters.
% INPUT  A, B: 'opvar' objects, as in QP_OPVAR; Xh: 'opvar', the basis
%        functions of X as its columns; nj: N x 1 double, the coefficients
%        per block; off: (N+1) x 1 double, the block offsets.
% OUTPUT H, f, c: n x n, n x 1 and 1 x 1 double;
%        Q: 'struct' with fields W, b, w, the sampled A phi_u, B and the
%           quadrature weights of each block row.
[M,N] = size(A,'block');   n = off(end);   q = A.dim_out;
Wp = cell(M,n);                                     % Wp{i,u} = polynomial q_i x 1, A_i phi_u
for j = 1:N
    b = Xh.C{j,j};   p = b.dims(1);   nZ = nj(j)/p;
    vn = b.vars.out;
    if isempty(vn),  error('qp_opvar:apply','assembly ''apply'' needs L2 input spaces (an R^p space has no variables).');  end
    Sj = full(b.params{1}(1:nZ,1:nZ));              % kron(S_1,...,S_nv), basis coefficients
    dm = zeros(1,0);   nprev = 1;                   % exponent tuples of the monomial index
    for k = 1:numel(vn)
        ek = b.ZL{k}(:);   dm = [repelem(dm,numel(ek),1),repmat(ek,nprev,1)];   nprev = nprev*numel(ek);
    end
    for cc = 1:p
        for k = 1:nZ
            u = off(j)+(cc-1)*nZ+k;
            phi = polynomial(sparse((1:nZ)',cc*ones(nZ,1),Sj(:,k),nZ,p),dm,vn,[p 1]);   % nterms x entries
            for i = 1:M
                if ~isempty(A.C{i,j}),  Wp{i,u} = apply_sopvar(A.C{i,j},phi);  end
            end
        end
    end
end
H = zeros(n);   f = zeros(n,1);   c = 0;
Q = struct('W',{cell(M,1)},'b',{cell(M,1)},'w',{cell(M,1)});   % samples, for the residual of a solution
for i = 1:M
    mask = A.space_out(i,:);   vr = A.vars(mask);   dom = A.dom(mask,:);   nv = numel(vr);
    Bi = [];   if ~isempty(B.C{i,1}),  Bi = apply_sopvar(B.C{i,1},polynomial(1));  end
    % quadrature exact for the products: nq = maxdeg+1 nodes per variable
    md = zeros(1,nv);
    allp = [Wp(i,:),{Bi}];
    for t = 1:numel(allp)
        w = allp{t};   if isempty(w) || ~isa(w,'polynomial'),  continue,  end
        for k = 1:numel(w.varname)
            col = find(strcmp(vr,w.varname{k}),1);
            if ~isempty(col) && ~isempty(w.degmat),  md(col) = max(md(col),full(max(w.degmat(:,k))));  end
        end
    end
    nq = md+1;   xs = cell(1,nv);   ws = cell(1,nv);
    for k = 1:nv
        % Gauss-Legendre nodes xk and weights wk on [-1,1] (Golub-Welsch),
        % then mapped onto dom(k,:)
        if nq(k)==1
            xk = 0;  wk = 2;
        else
            kk = 1:nq(k)-1;   bb = kk./sqrt(4*kk.^2-1);
            [V,D] = eig(diag(bb,1)+diag(bb,-1));
            [xk,io] = sort(diag(D));   wk = 2*V(1,io)'.^2;
        end
        xs{k} = dom(k,1)+(dom(k,2)-dom(k,1))*(xk+1)/2;   ws{k} = wk*(dom(k,2)-dom(k,1))/2;
    end
    % The tensor grid of nodes and weights; the samples of A_i phi_u (the
    % columns of Wr) and of B_i; their weighted products added to H, f, c
    [G{1:max(nv,1)}] = ndgrid(xs{:});   [Gw{1:max(nv,1)}] = ndgrid(ws{:});
    pts = zeros(numel(G{1}),nv);   wq = ones(numel(G{1}),1);
    for k = 1:nv,  pts(:,k) = G{k}(:);   wq = wq.*Gw{k}(:);  end
    npt = size(pts,1);   Wr = zeros(npt*q(i),n);
    for u = 1:n
        if ~isempty(Wp{i,u}),  Wr(:,u) = reshape(poly_vals(Wp{i,u},vr,pts,q(i)),[],1);  end
    end
    wts = repmat(wq,q(i),1);
    H = H + Wr'*(wts.*Wr);
    bv = zeros(npt*q(i),1);
    if ~isempty(Bi)
        bv = reshape(poly_vals(Bi,vr,pts,q(i)),[],1);
        f = f + Wr'*(wts.*bv);   c = c + bv'*(wts.*bv);
    end
    Q.W{i} = Wr;   Q.b{i} = bv;   Q.w{i} = wts;
end
end

function V = poly_vals(w,vr,pts,nr)
% V = POLY_VALS(W,VR,PTS,NR) the values of the polynomial w (nr x 1) at the
% points pts (columns = variables vr).
% INPUT  w: 'polynomial' or double, nr x 1; vr: cellstr, the variable names
%        of the columns of pts; pts: npt x numel(vr) double; nr: double.
% OUTPUT V: npt x nr double.
if ~isa(w,'polynomial'),  V = double(w).*ones(size(pts,1),nr);  return,  end
dmat = w.degmat;   cf = w.coefficient;
Mon = ones(size(pts,1),size(dmat,1));
for k = 1:numel(w.varname)
    col = find(strcmp(vr,w.varname{k}),1);
    if isempty(col),  error('qp_opvar:apply','Variable %s of a result is not an output variable.',w.varname{k});  end
    Mon = Mon.*(pts(:,col).^(full(dmat(:,k)).'));
end
V = Mon*full(cf);
end

function S = basis_coef(d,dom,type)
% S(e+1,k+1) = coefficient of s^e in the k-th basis polynomial, k = 0..d, on
% dom = [a,b]: 'legendre' orthonormal in L2(a,b), 'chebyshev' the T_k of the
% first kind in t = (2s-a-b)/(b-a). Built from the three-term recurrence in
% t, then composed with t = alpha*s + beta, in ascending powers.
% INPUT  d: double, the largest degree; dom: 1x2 double, [a,b];
%        type: char, 'legendre' or 'chebyshev'.
% OUTPUT S: (d+1) x (d+1) double, column k+1 the coefficients of p_k.
a = dom(1);   b = dom(2);   al = 2/(b-a);   be = -(a+b)/(b-a);
Pt = zeros(d+1);                                    % column k: coefficients of p_k in t
Pt(1,1) = 1;
if d>=1,  Pt(2,2) = 1;  end
for k = 1:d-1
    shifted = [0; Pt(1:d,k+1)];                     % t*p_k
    if strcmp(type,'legendre')
        Pt(:,k+2) = ((2*k+1)*shifted - k*Pt(:,k))/(k+1);
    else
        Pt(:,k+2) = 2*shifted - Pt(:,k);
    end
end
S = zeros(d+1);
for k = 0:d
    q = zeros(d+1,1);   base = 1;                   % base = (alpha*s+beta)^i
    for i = 0:k
        q(1:numel(base)) = q(1:numel(base)) + Pt(i+1,k+1)*base(:);
        base = conv(base,[be al]);
    end
    S(:,k+1) = q;
end
if strcmp(type,'legendre'),  S = S.*sqrt((2*(0:d)+1)/(b-a));  end
end
