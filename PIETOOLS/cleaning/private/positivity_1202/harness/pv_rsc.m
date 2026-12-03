function pv_rsc(H)
% PV_RSC(H) semantic tests of RESCALE_DOM, the unitary map of an 'opvar'
% object onto the unit box in PIETOOLS_positivity of the export H (local
% functions, read from the file text), without the inverse map:
% - 1-D: the eigenvalues of the Galerkin matrices (PIE_DISC, Legendre
%   degree 16) of P and of the rescaled P agree (U maps the orthonormal
%   Legendre basis of [a,b] onto that of [0,1]);
% - 2-D: in every parameter cell, the rescaled kernel at (xi,eta) equals
%   f*k(s(xi),s(eta)), f = prod b per integral direction times prod
%   sqrt(b) per variable of one side, at 50 random points (PARAMS2KERNEL);
% - ND_BOUND is invariant (Hilbert-Schmidt norms and sampled sup).
% MMP, 12/02/2026.
pv_setup(H);
tmp = fullfile(tempdir,'pv_rsc');   if ~exist(tmp,'dir'),   mkdir(tmp);     end
src = fileread(fullfile(H,'executives','PIETOOLS_positivity.m'));
i0 = strfind(src,'function m = coef_max(D)');
txt = ['function varargout = rsc_all(name,varargin)',newline, ...
       'f = str2func(name);  [varargout{1:nargout}] = f(varargin{:});',newline,'end',newline,newline,src(i0:end)];
fid = fopen(fullfile(tmp,'rsc_all.m'),'w');     fwrite(fid,txt);    fclose(fid);
addpath(tmp);   rehash;
rs = @(E,d) rsc_all('rescale_dom',E,d);     nd = @(E) rsc_all('nd_bound',E);
fails = 0;
% 1-D spectra
rng(4201);  pvar s s_dum
for k = 1:6
    a = sort(3*randn(1,2));     if diff(a)<0.3,     a(2) = a(1) + 1;   end
    n = randi(2);   q = randi([0 1]);
    opvar E;    E.I = a;
    E.R.R1 = rpm({s,s_dum},3,n,n);  E.R.R2 = rpm({s,s_dum},3,n,n);  E.R.R0 = rpm({s},4,n,n);
    if q>0,     E.P = randn(q);     E.Q1 = rpm({s},2,q,n);  E.Q2 = rpm({s},2,n,q);    end
    E = 0.5*(E + E');   Eu = rs(E,[0 1]);
    l1 = sort(eig(sym2(pie_disc(pie2piesim(piess(E,E)).T,16))));
    l2 = sort(eig(sym2(pie_disc(pie2piesim(piess(Eu,Eu)).T,16))));
    r = max(abs(l1-l2))/max(abs(l1));
    fails = fails + report(sprintf('1-D spectra %d [%.2f,%.2f] n%d q%d',k,a,n,q),r,1e-9);
    r = abs(nd(E)-nd(Eu))/nd(E);
    fails = fails + report(sprintf('1-D ND_BOUND invariant %d',k),r,1e-9);
end
% 2-D: every cell type on [2,3] x [-1,4], couplings with R on [1,3] x [0,2]
pvar s1 s2 s1_dum s2_dum
A = [2 3; -1 4];
opvar E;    E.I = A;
E.R22{2,2} = rpm({s1,s2,s1_dum,s2_dum},2,1,1);  E.R22{3,2} = rpm({s1,s2,s1_dum,s2_dum},2,1,1);
E.R22{1,1} = rpm({s1,s2},4,1,1);                E.R22{1,3} = rpm({s1,s2,s2_dum},3,1,1);
E.R22{2,1} = rpm({s1,s2,s1_dum},3,1,1);         E.R22{3,3} = rpm({s1,s2,s1_dum,s2_dum},2,1,1);
fails = fails + cells(E,rs(E,[0 1;0 1]),'2-D cells');
fails = fails + report('2-D ND_BOUND invariant',abs(nd(E)-nd(rs(E,[0 1;0 1])))/nd(E),1e-9);
E = mixedJ(-0.7,1.3,{'s1','s2'},[1 3;0 2]);
fails = fails + cells(E,rs(E,[0 1;0 1]),'2-D couplings');
fails = fails + report('2-D couplings ND_BOUND invariant',abs(nd(E)-nd(rs(E,[0 1;0 1])))/nd(E),1e-9);
fprintf('\nPV_RSC: %d failure(s)\n',fails);
if fails>0,     error('pv_rsc:fail','%d failure(s)',fails);   end
end

function f = cells(E,Eu,name)
% Kernel identity cell by cell, 50 random points
f = 0;  rng(4202);
vars = E.vars;  d0 = E.dom;     d1 = Eu.dom;
b = (d0(:,2)-d0(:,1))./(d1(:,2)-d1(:,1));     a = d0(:,1) - b.*d1(:,1);
for k = 1:numel(E.C)
    B0 = E.C{k};    B1 = Eu.C{k};
    if ~isa(B0,'sopvar'),   continue,   end
    vin = reshape(B0.vars.in,1,[]);     vout = reshape(B0.vars.out,1,[]);
    S3 = intersect(vin,vout);   n3 = numel(S3);
    nm = [vout, strcat(vin,'_dum')];    [~,ix] = ismember(regexprep(nm,'_dum$',''),vars);
    K0 = B0.kernels;    K1 = B1.kernels;
    for t = 1:numel(K0)
        gam = ones(1,n3);   if n3>0,    gam = gamma_of_cell(t,n3);  end
        fc = prod(b(ismember(vars,S3(gam>1))))*prod(sqrt(b(ismember(vars,setxor(vin,vout)))));
        X = d1(ix,1)' + (d1(ix,2)-d1(ix,1))'.*rand(50,numel(nm));
        Y = a(ix)' + b(ix)'.*X;
        v1 = evalk(K1{t},nm,X);     v0 = fc*evalk(K0{t},nm,Y);
        r = max(abs(v1(:)-v0(:)))/max(1,max(abs(v0(:))));
        f = f + report(sprintf('%s block %d cell %d',name,k,t),r,1e-10);
    end
end
end

function V = evalk(K,nm,X)
% the polynomial matrix K at the rows of X (columns: variables NM)
K = polynomial(K);  V = zeros(size(X,1),numel(K.coefficient(1,:)));
if isempty(K.degmat),   V = repmat(full(K.coefficient(:)).',size(X,1),1);  return,  end
[~,loc] = ismember(K.varname,nm);
mon = ones(size(X,1),size(K.degmat,1));
for j = 1:numel(loc),   mon = mon.*X(:,loc(j)).^(full(K.degmat(:,j)).');   end
V = mon*full(K.coefficient);
end

function M = sym2(M),   M = (M+M')/2;   end

function f = report(name,r,tol)
f = ~(r<=tol);  tf = {'ok','FAIL'};
fprintf('%-44s rel %.2e  %s\n',name,r,tf{f+1});
end

function M = rpm(v,d,r,c)
M = zeros(r,c)*v{1};
for i = 1:r
    for j = 1:c
        e = 0*v{1};     nv = numel(v);  D = dg(nv,d);
        for t = 1:size(D,1)
            mon = 1;    for u = 1:nv,   mon = mon*v{u}^D(t,u);  end
            e = e + randn*mon;
        end
        M(i,j) = e;
    end
end
end

function D = dg(n,d)
if n==1,    D = (0:d)';     return,     end
D = zeros(0,n);
for k = 0:d,    S = dg(n-1,d-k);    D = [D; k*ones(size(S,1),1), S]; end %#ok<AGROW>
end

function P = mixedJ(p,a,vars,dm)
% [p, a int; a, I] on R x L2 of the box DM in VARS
Q1 = int2opvar(a,struct('in',{vars},'out',{{}}),struct('in',dm,'out',zeros(0,2)));
Q2 = int2opvar(a,struct('in',{{}},'out',{vars}),struct('in',zeros(0,2),'out',dm));
E1 = eye_opvar(1,{{}},zeros(0,2));
I = eye_opvar(int2opvar(1,vars,dm));
P = [p*E1, Q1; Q2, I];
end
