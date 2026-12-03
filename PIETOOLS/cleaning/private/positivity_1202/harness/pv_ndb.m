function pv_ndb(H)
% PV_NDB(H) semantic tests of ND_BOUND, the operator-norm bound of
% PIETOOLS_positivity in the export H for two or more spatial variables,
% read from the file text (local functions): against OPNORM_BOUND on 1-D
% operators (the same bound from the kernels of PIE2PIESIM), and on 2-D
% and 3-D operators against quadrature of the polynomial kernels as
% assigned: a multiplier (sup), a 2 x 2 multiplier (sup of the spectral
% norm), a double integral (Hilbert-Schmidt over the boxes), a cell
% multiplier in s1 and integral in s2, couplings with R, and a 3-D full
% integral. MMP, 12/02/2026.
pv_setup(H);
tmp = fullfile(tempdir,'pv_ndb');   if ~exist(tmp,'dir'),   mkdir(tmp);     end
src = fileread(fullfile(H,'executives','PIETOOLS_positivity.m'));
i0 = strfind(src,'function m = coef_max(D)');
txt = ['function varargout = ndb_all(name,varargin)',newline, ...
       'f = str2func(name);  [varargout{1:nargout}] = f(varargin{:});',newline,'end',newline,newline,src(i0:end)];
fid = fopen(fullfile(tmp,'ndb_all.m'),'w');     fwrite(fid,txt);    fclose(fid);
addpath(tmp);   rehash;
nd = @(E) ndb_all('nd_bound',E);    ob = @(E) ndb_all('opnorm_bound',E);
fails = 0;
% 1-D: ND_BOUND against OPNORM_BOUND (multiplier sampled at 401 vs 2001)
rng(4101);  pvar s s_dum
for k = 1:8
    a = sort(3*randn(1,2));     if diff(a)<0.3,     a(2) = a(1) + 1;   end
    n = randi(2);   q = randi([0 2]);
    opvar E;    E.I = a;
    E.R.R1 = rpm({s,s_dum},3,n,n);  E.R.R2 = rpm({s,s_dum},3,n,n);  E.R.R0 = rpm({s},4,n,n);
    if q>0,     E.P = randn(q);     E.Q1 = rpm({s},2,q,n);  E.Q2 = rpm({s},2,n,q);    end
    b1 = nd(E);     b2 = ob(E);     r = abs(b1-b2)/b2;
    fails = fails + report(sprintf('1-D %d [%.2f,%.2f] n%d q%d',k,a,n,q),b1,b2,r,1e-4);
end
% 2-D, on a box away from the origin
pvar s1 s2 s1_dum s2_dum
A = [2 3; 3 5];     [x1,w1] = gl(14,A(1,:));    [x2,w2] = gl(14,A(2,:));
% (a) multiplier: sup |m| on a 801^2 grid
m = rpm({s1,s2},5,1,1);
opvar E;    E.I = A;    E.R22{1,1} = m;
[X,Y] = ndgrid(linspace(A(1,1),A(1,2),801),linspace(A(2,1),A(2,2),801));
ref = max(abs(pv_peval(m,{'s1','s2'},[X(:),Y(:)])));
fails = fails + report('2-D multiplier',nd(E),ref,abs(nd(E)-ref)/ref,1e-3);
% (b) 2 x 2 multiplier: sup of the spectral norm
M = rpm({s1,s2},3,2,2);
opvar E;    E.I = A;    E.R22{1,1} = M;
[X,Y] = ndgrid(linspace(A(1,1),A(1,2),101),linspace(A(2,1),A(2,2),101));  Z = [X(:),Y(:)];
V = zeros(size(Z,1),2,2);   for i = 1:2,  for j = 1:2,  V(:,i,j) = pv_peval(M(i,j),{'s1','s2'},Z);  end,  end
ref = 0;    for t = 1:size(Z,1),    ref = max(ref,norm(reshape(V(t,:,:),2,2)));   end
fails = fails + report('2-D 2x2 multiplier',nd(E),ref,abs(nd(E)-ref)/ref,1e-10);
% (c) double integral, lower in both: HS over the boxes
kk = rpm({s1,s2,s1_dum,s2_dum},2,1,1);
opvar E;    E.I = A;    E.R22{2,2} = kk;
[Z1,Z2,Z3,Z4] = ndgrid(x1,x2,x1,x2);    
Wg = reshape(w1,[],1,1,1).*reshape(w2,1,[],1,1).*reshape(w1,1,1,[],1).*reshape(w2,1,1,1,[]);
v = pv_peval(kk,{'s1','s2','s1_dum','s2_dum'},[Z1(:),Z2(:),Z3(:),Z4(:)]);
ref = sqrt(sum(Wg(:).*v.^2));
fails = fails + report('2-D double integral',nd(E),ref,abs(nd(E)-ref)/ref,1e-10);
% (d) multiplier in s1, upper integral in s2: max over 401 s1 of the HS in s2
kk = rpm({s1,s2,s2_dum},3,1,1);
opvar E;    E.I = A;    E.R22{1,3} = kk;
g1 = linspace(A(1,1),A(1,2),401);   [Z2,Z4] = ndgrid(x2,x2);    w24 = w2*w2.';
ref = 0;
for t = 1:numel(g1)
    v = pv_peval(kk,{'s1','s2','s2_dum'},[repmat(g1(t),numel(Z2),1),Z2(:),Z4(:)]);
    ref = max(ref,sqrt(sum(w24(:).*v.^2)));
end
fails = fails + report('2-D mult x integral',nd(E),ref,abs(nd(E)-ref)/ref,1e-10);
% (e) [p, a int; a, I] on R x L2[0,1]^2: |p| + 2|a| + 1
p = -0.7;   a = 1.3;
E = mixedJ(p,a,{'s1','s2'});    ref = abs(p) + 2*abs(a) + 1;
fails = fails + report('2-D couplings with R',nd(E),ref,abs(nd(E)-ref)/ref,1e-10);
% (f) 3-D full integral J on [0,1]^3: 8 cells, kernel 1, HS 1 each
J = int2opvar(1,{'s1','s2','s3'},repmat([0 1],3,1));
fails = fails + report('3-D full integral (8 cells)',nd(J),8,abs(nd(J)-8)/8,1e-10);
fails = fails + report('3-D I - 0.5 J',nd(eye_opvar(J)-0.5*J),5,abs(nd(eye_opvar(J)-0.5*J)-5)/5,1e-10);
fprintf('\nPV_NDB: %d failure(s)\n',fails);
if fails>0,     error('pv_ndb:fail','%d failure(s)',fails);   end
end

function f = report(name,b,ref,r,tol)
f = ~(r<=tol);
tf = {'ok','FAIL'};
fprintf('%-34s nd %.10g  ref %.10g  rel %.2e  %s\n',name,b,ref,r,tf{f+1});
end

function M = rpm(v,d,r,c)
% r x c matrix of random polynomials of total degree d in the variables v
M = zeros(r,c)*v{1};
for i = 1:r
    for j = 1:c
        e = 0*v{1};     nv = numel(v);
        D = dg(nv,d);
        for t = 1:size(D,1)
            mon = 1;    for u = 1:nv,   mon = mon*v{u}^D(t,u);  end
            e = e + randn*mon;
        end
        M(i,j) = e;
    end
end
end

function D = dg(n,d)
% all exponent rows of n variables with total degree <= d
if n==1,    D = (0:d)';     return,     end
D = zeros(0,n);
for k = 0:d,    S = dg(n-1,d-k);    D = [D; k*ones(size(S,1),1), S]; end %#ok<AGROW>
end

function [x,w] = gl(n,ab)
k = 1:n-1;  be = k./sqrt(4*k.^2-1);
[Q,D] = eig(diag(be,1)+diag(be,-1));
[x,i] = sort(diag(D));  w = 2*Q(1,i).^2;
x = (ab(2)-ab(1))/2*x + (ab(1)+ab(2))/2;    w = (ab(2)-ab(1))/2*w(:);
end

function P = mixedJ(p,a,vars)
% [p, a int; a, I] on R x L2 of the unit box in VARS
nv = numel(vars);   dm = repmat([0 1],nv,1);
Q1 = int2opvar(a,struct('in',{vars},'out',{{}}),struct('in',dm,'out',zeros(0,2)));
Q2 = int2opvar(a,struct('in',{{}},'out',{vars}),struct('in',zeros(0,2),'out',dm));
E1 = eye_opvar(1,{{}},zeros(0,2));
I = eye_opvar(int2opvar(1,vars,dm));
P = [p*E1, Q1; Q2, I];
end
