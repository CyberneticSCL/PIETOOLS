function pv_A(H,parts,tier)
% PV_A(H,PARTS,TIER) phase A of PLAN.md on the export H: for each family in
% PARTS (cellstr of 'F1'..'F8', 'G1'..'G5', 'H1', 'H2'), operators with a
% known least spectral value, each run by PV_SWEEP at the offsets DELTAS
% in the tier TIER (default 'light'); rows appended to
% results/A_<family>_<tier>.csv. Seeds fixed per family.
% MMP, 12/02/2026.
if nargin<3 || isempty(tier),   tier = 'light';     end
pv_setup(H);
st = lpisettings(tier);     st.sop.verbose = false;
deltas = [-0.1 -1e-2 -1e-3 -1e-5 1e-5 1e-3 1e-2 0.1];
here = fileparts(mfilename('fullpath'));
for p = parts
    fam = p{1};
    fprintf('\n######## %s (%s) %s\n',fam,tier,char(datetime('now')));
    cs = feval(['fam_',fam]);
    out = fullfile(pv_res(),sprintf('A_%s_%s.csv',fam,tier));
    for k = 1:numel(cs)
        rows = pv_sweep(fam,cs(k).name,cs(k).P,cs(k).truth,deltas,st,tier);
        pv_write(out,rows);
    end
    fprintf('######## %s done %s, peak %.2f GB\n',fam,char(datetime('now')),pv_peak());
end
end

%% 1-D families
function cs = fam_F1()
% Scalar polynomial multipliers m(s), degree 1-6, on random intervals:
% lam = min over [a,b] of m, from the endpoints and the real roots of m'
rng(1201);  pvar s
cs = [];
for k = 1:60
    d = randi([1 6]);   c = randn(1,d+1);   a = round(randn,2);    b = round(a + 0.5 + 2*rand,2);
    m = 0;  for j = 0:d,    m = m + c(j+1)*s^j;     end
    pc = fliplr(c);     r = roots(polyder(pc));
    r = real(r(abs(imag(r))<1e-12 & real(r)>a & real(r)<b));
    lam = min(polyval(pc,[a; b; r]));
    opvar P;    P.I = [a b];    P.R.R0 = m;
    cs = addc(cs,sprintf('m%02d d%d [%g,%g]',k,d,a,b),P,'exact',lam,NaN);
end
end

function cs = fam_F2()
% Symmetric matrix multipliers M(s), n = 2-3, degree <= 3, on [0,1]: lam
% from a grid of 20001 points refined by fminbnd
rng(1202);  pvar s
cs = [];
for k = 1:30
    n = randi([2 3]);   d = randi([1 3]);
    A = cell(1,d+1);    for j = 1:d+1,  B = randn(n);   A{j} = (B+B')/2;    end
    M = A{1};   for j = 1:d,    M = M + A{j+1}*s^j;     end
    f = @(x) min(eig(evalm(A,x)));
    g = linspace(0,1,20001);    v = arrayfun(f,g);  [lam,i] = min(v);
    lo = g(max(i-1,1));     hi = g(min(i+1,numel(g)));
    [~,fv] = fminbnd(f,lo,hi,optimset('TolX',1e-12));  lam = min(lam,fv);
    opvar P;    P.R.R0 = M;
    cs = addc(cs,sprintf('M%02d n%d d%d',k,n,d),P,'grid',lam,NaN);
end
end

function cs = fam_F3()
% I - c T'T, T the heat operator with DD or DN conditions on [0,1], c =
% kappa/lam_max(T'T): lam = 1 - kappa
cs = [];
for bc = {'DD','DN'}
    T = pv_heat(1,bc);  TT = T'*T;  I = eye_opvar(TT);
    lmax = 1/pi^4;  if strcmp(bc{1},'DN'),  lmax = 16/pi^4;     end
    for kap = [0.5 0.9 1.5]
        cs = addc(cs,sprintf('%s kappa %g',bc{1},kap),I - (kap/lmax)*TT,'exact',1-kap,NaN);
    end
end
end

function cs = fam_F4()
% I + cK, K the Volterra operator: (K+K')/2 = J/2, lam = min(1, 1 + c/2)
opvar K;    K.R.R1 = 1;     I = eye_opvar(K);
cs = [];
for c = [-3 -1 1 2]
    cs = addc(cs,sprintf('I%+gK',c),I + c*K,'exact',min(1,1+c/2),NaN);
end
end

function cs = fam_F5()
% [p, a int_0^1; a, I] on R x L2[0,1]: lam = min(1, lam_min([p a; a 1]))
rng(1205);
cs = [];
for k = 1:30
    p = round(2*randn,3);   a = round(2*randn,3);
    opvar P;    P.P = p;    P.Q1 = a;   P.Q2 = a;   P.R.R0 = 1;
    cs = addc(cs,sprintf('p %g a %g',p,a),P,'exact',min(1,min(eig([p a; a 1]))),NaN);
end
end

function cs = fam_F6()
% Random alpha I + K, K with polynomial kernels of degree <= 3 on [0,1]:
% self-adjoint (R2 = R1(th,s)'), not self-adjoint (R2 independent), and
% R^m x L2^n couplings (m, n <= 2) with R0 = alpha I; lam from Galerkin
% at N = 24, 36, 48 (kind 'galerkin' when N = 36 and 48 agree to 1e-9)
rng(1206);  pvar s s_dum
cs = [];
for k = 1:60
    al = 0.5 + 1.5*rand;    d = randi([1 3]);
    if k<=20            % self-adjoint, scalar
        k1 = rpoly2(s,s_dum,d);
        opvar P;    P.R.R0 = al;    P.R.R1 = k1;    P.R.R2 = pv_swap(k1,s,s_dum)';
        nm = sprintf('sa%02d d%d',k,d);
    elseif k<=40        % not self-adjoint
        opvar P;    P.R.R0 = al;    P.R.R1 = rpoly2(s,s_dum,d);     P.R.R2 = rpoly2(s,s_dum,d);
        nm = sprintf('ns%02d d%d',k,d);
    else                % R^m x L2^n, self-adjoint
        m = randi([1 2]);   n = randi([1 2]);
        B = randn(m);   Q1 = zeros(m,n)*s;
        for i = 1:m,  for j = 1:n,  Q1(i,j) = rpoly1(s,2);   end,  end
        R1 = zeros(n)*s;
        for i = 1:n,  for j = 1:n,  R1(i,j) = rpoly2(s,s_dum,d);   end,  end
        opvar P;    P.P = (B+B')/2;     P.Q1 = Q1;  P.Q2 = Q1';     P.R.R0 = al*eye(n);
        P.R.R1 = R1;    P.R.R2 = pv_swap(R1,s,s_dum)';
        nm = sprintf('mx%02d m%d n%d d%d',k,m,n,d);
    end
    lg = pv_gal1d(P,[24 36 48]);
    kind = 'galerkin';  if abs(lg(2)-lg(3))>1e-9*max(1,abs(lg(3))),  kind = 'galerkin-unconverged';  end
    cs = addc(cs,nm,P,kind,NaN,lg(3));
end
end

function cs = fam_F7()
% Symmetric matrices, no spatial variable: lam = min(eig)
rng(1207);
cs = [];
for k = 1:20
    n = randi([1 4]);   B = randn(n);   A = (B+B')/2;
    opvar P;    P.P = A;
    cs = addc(cs,sprintf('A%02d n%d',k,n),P,'exact',min(eig(A)),NaN);
end
end

function cs = fam_F8()
% The zero operator on L2[0,1] and on R^2 x L2[0,1]: lam = 0
opvar Z1;   Z1.R.R0 = 0;
opvar Z2;   Z2.P = zeros(2);    Z2.Q1 = zeros(2,1);    Z2.Q2 = zeros(1,2);    Z2.R.R0 = 0;
cs = addc([],'0 on L2',Z1,'exact',0,NaN);
cs = addc(cs,'0 on R2xL2',Z2,'exact',0,NaN);
end

%% 2-D and 3-D families
function cs = fam_G1()
% Multipliers m(x,y), degree <= 3, on [0,1]^2: lam from a 401^2 grid
% refined by fminsearch (clamped to the box)
rng(1211);  pvar x y
cs = [];
for k = 1:20
    d = randi([1 3]);   m = 0;
    for i = 0:d,  for j = 0:d-i,  m = m + randn*x^i*y^j;   end,  end
    [X,Y] = meshgrid(linspace(0,1,401));    v = pv_peval(m,{'x','y'},[X(:),Y(:)]);
    [lam,i0] = min(v);
    f = @(z) pv_peval(m,{'x','y'},min(max(z(:)',0),1));
    [~,fv] = fminsearch(f,[X(i0),Y(i0)],optimset('TolX',1e-12,'TolFun',1e-14));    lam = min(lam,fv);
    opvar P;    P.R22{1,1} = m;
    cs = addc(cs,sprintf('m%02d d%d',k,d),P,'grid',lam,NaN);
end
end

function cs = fam_G2()
% I - c T2, T2 = T_y T_x > 0 of the 2-D heat equation: lam_max(T2) = 1/pi^4
% (DD,DD) or 4/pi^4 (DD,DN); c = kappa/lam_max: lam = 1 - kappa
cs = [];
for bc = {{'DD','DD'},{'DD','DN'}}
    T2 = pv_heat(2,bc{1});  I = eye_opvar(T2);
    lmax = 1/pi^4;  if strcmp(bc{1}{2},'DN'),  lmax = 4/pi^4;  end
    for kap = [0.5 1.5]
        cs = addc(cs,sprintf('%s-%s kappa %g',bc{1}{1},bc{1}{2},kap),I - (kap/lmax)*T2,'exact',1-kap,NaN);
    end
end
end

function cs = fam_G3()
% I - cJ, J the integral over [0,1]^2 (eigenvalue 1 on the constants, 0 on
% their complement): lam = min(1, 1 - c)
J = int2opvar(1,{'x','y'},[0 1;0 1]);   I = eye_opvar(J);
cs = [];
for c = [-1 0.5 1.5]
    cs = addc(cs,sprintf('I-%gJ',c),I - c*J,'exact',min(1,1-c),NaN);
end
end

function cs = fam_G4()
% [p, a int; a, I] on R x L2[0,1]^2: lam = min(1, lam_min([p a; a 1]))
rng(1214);
cs = [];
for k = 1:10
    p = round(2*randn,3);   a = round(2*randn,3);
    cs = addc(cs,sprintf('p %g a %g',p,a),mixedJ(p,a,{'x','y'}),'exact',min(1,min(eig([p a; a 1]))),NaN);
end
end

function cs = fam_G5()
% blkdiag of multipliers m1(x) on L2[0,1] and m2(y) on L2[0,1]: two spaces
% in two variables; lam = min of the two minima (roots of m1', m2')
rng(1215);  pvar x y
cs = [];
for k = 1:10
    d1 = randi([1 4]);  d2 = randi([1 4]);  c1 = randn(1,d1+1);     c2 = randn(1,d2+1);
    m1 = 0;  for j = 0:d1,  m1 = m1 + c1(j+1)*x^j;   end
    m2 = 0;  for j = 0:d2,  m2 = m2 + c2(j+1)*y^j;   end
    opvar Px;   Px.R.R0 = m1;
    opvar Py;   Py.R.R0 = m2;
    lam = min(min1(c1),min1(c2));
    cs = addc(cs,sprintf('bd%02d d%d,%d',k,d1,d2),blkdiag(Px,Py),'exact',lam,NaN);
end
end

function cs = fam_H1()
% I - cJ on [0,1]^3: lam = min(1, 1 - c)
J = int2opvar(1,{'s1','s2','s3'},repmat([0 1],3,1));   I = eye_opvar(J);
cs = [];
for c = [0.5 1.5]
    cs = addc(cs,sprintf('I-%gJ3',c),I - c*J,'exact',1-c,NaN);
end
end

function cs = fam_H2()
% [p, a int; a, I] on R x L2[0,1]^3
rng(1222);
cs = [];
for k = 1:5
    p = round(2*randn,3);   a = round(2*randn,3);
    cs = addc(cs,sprintf('p %g a %g',p,a),mixedJ(p,a,{'s1','s2','s3'}),'exact',min(1,min(eig([p a; a 1]))),NaN);
end
end

%% Helpers
function cs = addc(cs,name,P,kind,lam,lamg)
c = struct('name',name,'P',P,'truth',struct('kind',kind,'lam',lam,'lam_gal',lamg));
if isempty(cs),     cs = c;     else,   cs(end+1) = c;  end
end

function M = evalm(A,x)
M = A{1};   for j = 2:numel(A),     M = M + A{j}*x^(j-1);   end
end

function q = rpoly2(s,t,d)
% Random polynomial in s, t of total degree <= d
q = 0*s;
for i = 0:d,  for j = 0:d-i,  q = q + randn*s^i*t^j;   end,  end
end

function q = rpoly1(s,d)
q = 0*s;    for i = 0:d,    q = q + randn*s^i;  end
end

function v = min1(c)
% The minimum over [0,1] of the polynomial with coefficients c (ascending)
pc = fliplr(c);     r = roots(polyder(pc));
r = real(r(abs(imag(r))<1e-12 & real(r)>0 & real(r)<1));
v = min(polyval(pc,[0; 1; r]));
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
