function cs = pv_fam(name)
% CS = PV_FAM(NAME) the cases of the family NAME ('F1'..'F12', 'F1x',
% 'F1y', 'F6x', 'F6y', 'G1'..'G16', 'H1'..'H9'), as in PV_A: a struct
% array with fields name, P (the 'opvar' operator) and truth (kind, lam,
% lam_gal). A copy of the family generators of PV_A, plus the families
% added later in the window (F1x, F1y, F6x, F6y, F9-F12, G6-G16, H3-H9),
% callable by the other drivers.
% MMP, 12/02/2026.
cs = feval(['fam_',name]);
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

function cs = fam_G6()
% Tensor sums A (x) I + I (x) B on L2[0,1]^2, A = alA I + K_A on L2[x] and
% B = alB I + K_B on L2[y] self-adjoint with polynomial kernels of degree
% <= 2: the spectrum is sigma(A) + sigma(B), so lam = lam(A) + lam(B),
% each from a 1-D Galerkin (N = 24, 36, 48), an upper bound (kind
% 'galerkin'). R22{i,j}: i the part in x, j in y (1 multiplier, 2 lower,
% 3 upper integral).
rng(1216);  pvar x x_dum y y_dum
cs = [];
for k = 1:10
    alA = 0.5 + rand;   alB = 0.5 + rand;
    kA = rpoly2(x,x_dum,randi([1 2]));  kB = rpoly2(y,y_dum,randi([1 2]));
    kA2 = pv_swap(kA,x,x_dum);      kB2 = pv_swap(kB,y,y_dum);
    % kernels first: a constant first write fixes the default variable s
    opvar A;    A.R.R1 = kA;    A.R.R2 = kA2;   A.R.R0 = alA;
    opvar B;    B.R.R1 = kB;    B.R.R2 = kB2;   B.R.R0 = alB;
    la = pv_gal1d(A,[24 36 48]);    lb = pv_gal1d(B,[24 36 48]);
    % register x, y and their dummies by a kernel in all four, then zero it
    % (no term of P depends on both x and y)
    opvar P;
    P.R22{2,2} = x*x_dum*y*y_dum;   P.R22{2,2} = 0;
    P.R22{1,1} = alA + alB;
    P.R22{2,1} = kA;    P.R22{3,1} = kA2;
    P.R22{1,2} = kB;    P.R22{1,3} = kB2;
    kind = 'galerkin';
    if abs(la(2)-la(3))>1e-9 || abs(lb(2)-lb(3))>1e-9,  kind = 'galerkin-unconverged';  end
    cs = addc(cs,sprintf('ts%02d',k),P,kind,NaN,la(3)+lb(3));
end
end

function cs = fam_G7()
% I - cJ on the box [-1,2] x [0,3], J the integral over the box: J has the
% eigenvalue 9 (the area) on the constants and 0 on their complement, so
% lam = min(1, 1 - 9c)
J = int2opvar(1,{'x','y'},[-1 2;0 3]);  I = eye_opvar(J);
cs = [];
for c = [0.05 0.2]
    cs = addc(cs,sprintf('I-%gJ box',c),I - c*J,'exact',min(1,1-9*c),NaN);
end
end

function cs = fam_G8()
% I + c K_x on L2[0,1]^2, K_x the Volterra operator in x: (K_x + K_x')/2 =
% J_x/2 (x) I_y, J_x the projection on the functions constant in x, so
% lam = min(1, 1 + c/2); not self-adjoint
pvar x x_dum y y_dum
cs = [];
for c = [1 -3]
    opvar P;    % register x, y and their dummies, then zero that kernel
    P.R22{2,2} = x*x_dum*y*y_dum;   P.R22{2,2} = 0;
    P.R22{1,1} = 1;     P.R22{2,1} = c;
    cs = addc(cs,sprintf('I%+gKx',c),P,'exact',min(1,1+c/2),NaN);
end
end

function cs = fam_G9()
% Multipliers m(s1,s2), degree 2-5, on the box [2,3] x [3,5] (away from
% the origin): lam from a 401^2 grid refined by fminsearch (clamped)
rng(1219);  pvar s1 s2
cs = [];    a = [2 3;3 5];
for k = 1:12
    d = randi([2 5]);   m = 0;
    for i = 0:d,  for j = 0:d-i,  m = m + randn*s1^i*s2^j;   end,  end
    [X,Y] = meshgrid(linspace(a(1,1),a(1,2),401),linspace(a(2,1),a(2,2),401));
    v = pv_peval(m,{'s1','s2'},[X(:),Y(:)]);    [lam,i0] = min(v);
    f = @(z) pv_peval(m,{'s1','s2'},[min(max(z(1),a(1,1)),a(1,2)), min(max(z(2),a(2,1)),a(2,2))]);
    [~,fv] = fminsearch(f,[X(i0),Y(i0)],optimset('TolX',1e-12,'TolFun',1e-14));    lam = min(lam,fv);
    opvar P;    P.I = a;    P.R22{1,1} = m;
    cs = addc(cs,sprintf('b%02d d%d',k,d),P,'grid',lam,NaN);
end
end

function cs = fam_F1x()
% 200 scalar polynomial multipliers, degree 1-10, random intervals (exact)
rng(1301);  pvar s
cs = [];
for k = 1:200
    d = randi([1 10]);  c = randn(1,d+1);   a = round(randn,2);    b = round(a + 0.2 + 2*rand,2);
    m = 0;  for j = 0:d,    m = m + c(j+1)*s^j;     end
    pc = fliplr(c);     r = roots(polyder(pc));
    r = real(r(abs(imag(r))<1e-12 & real(r)>a & real(r)<b));
    opvar P;    P.I = [a b];    P.R.R0 = m;
    cs = addc(cs,sprintf('x%03d d%d [%g;%g]',k,d,a,b),P,'exact',min(polyval(pc,[a; b; r])),NaN);
end
end

function cs = fam_F6x()
% 120 self-adjoint alpha I + K, kernel degree <= 4, random intervals
% (Galerkin at N = 24, 36, 48)
rng(1306);  pvar s s_dum
cs = [];
for k = 1:120
    al = 0.2 + 2*rand;  d = randi([1 4]);   a = round(randn,2);    b = round(a + 0.3 + 2*rand,2);
    k1 = rpoly2(s,s_dum,d);
    opvar P;    P.I = [a b];    P.R.R1 = k1;    P.R.R2 = pv_swap(k1,s,s_dum)';  P.R.R0 = al;
    lg = pv_gal1d(P,[24 36 48]);
    kind = 'galerkin';  if abs(lg(2)-lg(3))>1e-9*max(1,abs(lg(3))),  kind = 'galerkin-unconverged';  end
    cs = addc(cs,sprintf('y%03d d%d [%g;%g]',k,d,a,b),P,kind,NaN,lg(3));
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

function cs = fam_F9()
% [p, a int; a, I] on R x L2[a0,b0], random intervals: with e = 1/sqrt(L)
% the unit constant, L = b0 - a0, lam = min(1, lam_min([p a*sqrt(L); a*sqrt(L) 1]))
rng(1209);  cs = boxJ(30,1);
end

function cs = fam_G10()
% The same on R x L2 of random boxes in 2 variables (L the area)
rng(1210);  cs = boxJ(12,2);
end

function cs = fam_H3()
% The same on R x L2 of random boxes in 3 variables (L the volume)
rng(1211);  cs = boxJ(5,3);
end

function cs = fam_F10()
% I + cK on L2[a0,b0], K the Volterra operator from a0, random intervals:
% (K+K')/2 = J/2, J = int_a0^b0 (eigenvalue L = b0 - a0 on the constants),
% lam = min(1, 1 + c L/2)
rng(1212);  cs = [];
for k = 1:20
    c = round(-2 + 4*rand,2);   a0 = round(-3 + 6*rand,2);  L = round(0.3 + 2.7*rand,2);
    opvar K;    K.I = [a0 a0+L];    K.R.R1 = 1;
    cs = addc(cs,sprintf('I%+gK on [%g,%g]',c,a0,a0+L),eye_opvar(K) + c*K,'exact',min(1,1+c*L/2),NaN);
end
end

function cs = fam_G11()
% I + cK_x on L2 of random boxes, (K_x u)(x,y) = int_a1^x u(t,y) dt: the
% symmetric part I + (c/2) J_x, J_x the integral over x (eigenvalue L_x
% on the functions constant in x), lam = min(1, 1 + c L_x/2)
rng(1213);  cs = [];
for k = 1:12
    c = round(-2 + 4*rand,2);   lo = round(-3 + 6*rand(2,1),2);   w = round(0.3 + 2.7*rand(2,1),2);
    opvar P;    P.I = [lo, lo + w];     P.R22{1,1} = 1;     P.R22{2,1} = c;
    cs = addc(cs,sprintf('I%+gKx box %s',c,mat2str([lo, lo + w])),P,'exact',min(1,1+c*w(1)/2),NaN);
end
end

function cs = fam_G12()
% G6 on random boxes away from the origin: A (x) I + I (x) B on L2 of
% [a1,b1] x [a2,b2], A = alA I + K_A in s1 and B = alB I + K_B in s2
% self-adjoint with kernels of degree <= 2: lam = lam(A) + lam(B), each from
% a 1-D Galerkin on its interval (N = 24, 36, 48; kind 'galerkin')
rng(1217);  pvar s s_dum s1 s1_dum s2 s2_dum
cs = [];
for k = 1:10
    alA = 0.5 + rand;   alB = 0.5 + rand;
    lo = round(-3 + 6*rand(2,1),2);   w = round(0.3 + 2.7*rand(2,1),2);   dm = [lo, lo + w];
    dA = randi([1 2]);  dB = randi([1 2]);
    cA = randn(1,(dA+1)*(dA+2)/2);    cB = randn(1,(dB+1)*(dB+2)/2);
    kA = cpoly2(cA,s,s_dum,dA);     kB = cpoly2(cB,s,s_dum,dB);
    opvar A;    A.I = dm(1,:);  A.R.R1 = kA;    A.R.R2 = pv_swap(kA,s,s_dum);   A.R.R0 = alA;
    opvar B;    B.I = dm(2,:);  B.R.R1 = kB;    B.R.R2 = pv_swap(kB,s,s_dum);   B.R.R0 = alB;
    la = pv_gal1d(A,[24 36 48]);    lb = pv_gal1d(B,[24 36 48]);
    kA1 = cpoly2(cA,s1,s1_dum,dA);  kB2 = cpoly2(cB,s2,s2_dum,dB);
    % a domain set first names the variables s1, s2
    opvar P;    P.I = dm;
    P.R22{1,1} = alA + alB;
    P.R22{2,1} = kA1;   P.R22{3,1} = pv_swap(kA1,s1,s1_dum);
    P.R22{1,2} = kB2;   P.R22{1,3} = pv_swap(kB2,s2,s2_dum);
    kind = 'galerkin';
    if abs(la(2)-la(3))>1e-9*max(1,abs(la(3))) || abs(lb(2)-lb(3))>1e-9*max(1,abs(lb(3))),  kind = 'galerkin-unconverged';  end
    cs = addc(cs,sprintf('tb%02d box %s',k,mat2str(dm)),P,kind,NaN,la(3)+lb(3));
end
end

function cs = fam_H4()
% I - cJ on L2 of the box [0,2]x[1,2]x[-1,0.5] (volume 3), J the integral
% over the box (eigenvalue 3 on the constants): c = 0.1, lam = 0.7
dm = [0 2;1 2;-1 0.5];
J = int2opvar(1,{'s1','s2','s3'},dm);
cs = addc([],'I-0.1J box',eye_opvar(J) - 0.1*J,'exact',0.7,NaN);
end

function q = cpoly2(c,s,t,d)
% sum over i + j <= d of c(k) s^i t^j, k counting in the order of RPOLY2
q = 0*s;    k = 0;
for i = 0:d,  for j = 0:d-i,  k = k + 1;  q = q + c(k)*s^i*t^j;   end,  end
end

function cs = fam_G13()
% Symmetric 2 x 2 matrix multipliers M(s1,s2), total degree <= 2, on random
% boxes: lam = min over the box of lam_min(M), from a 201^2 grid refined by
% fminsearch (clamped to the box)
rng(1219);  pvar s1 s2
cs = [];
for k = 1:12
    d = randi([1 2]);   lo = round(-3 + 6*rand(2,1),2);   w = round(0.3 + 2.7*rand(2,1),2);   dm = [lo, lo + w];
    M = zeros(2)*s1;
    for i = 0:d,  for j = 0:d-i,  B = randn(2);   M = M + (B+B')/2*s1^i*s2^j;   end,  end
    [X,Y] = meshgrid(linspace(dm(1,1),dm(1,2),201),linspace(dm(2,1),dm(2,2),201));   Z = [X(:),Y(:)];
    e = @(Z) [pv_peval(M(1,1),{'s1','s2'},Z), pv_peval(M(1,2),{'s1','s2'},Z), pv_peval(M(2,2),{'s1','s2'},Z)];
    lmin = @(V) (V(:,1)+V(:,3))/2 - sqrt(((V(:,1)-V(:,3))/2).^2 + V(:,2).^2);
    v = lmin(e(Z));     [lam,i0] = min(v);
    f = @(z) lmin(e([min(max(z(1),dm(1,1)),dm(1,2)), min(max(z(2),dm(2,1)),dm(2,2))]));
    [~,fv] = fminsearch(f,Z(i0,:),optimset('TolX',1e-12,'TolFun',1e-14));   lam = min(lam,fv);
    % a domain set first names the variables s1, s2
    opvar P;    P.I = dm;   P.R22{1,1} = M;
    cs = addc(cs,sprintf('M%02d d%d box %s',k,d,mat2str(dm)),P,'grid',lam,NaN);
end
end

function cs = fam_F11()
% 30 self-adjoint alpha I + K on long intervals (length 5-20, left end in
% [-10,10]), kernel degree <= 3 scaled by 1/(L max(|a|,|b|)^d) so that
% ||K|| stays of order 1; Galerkin at N = 24, 36, 48
rng(1220);  pvar s s_dum
cs = [];
for k = 1:30
    al = 0.2 + 2*rand;  d = randi([1 3]);   a = round(-10 + 20*rand,2);   b = round(a + 5 + 15*rand,2);
    k1 = rpoly2(s,s_dum,d)/((b-a)*max(abs([a b]))^d);
    opvar P;    P.I = [a b];    P.R.R1 = k1;    P.R.R2 = pv_swap(k1,s,s_dum)';  P.R.R0 = al;
    lg = pv_gal1d(P,[24 36 48]);
    kind = 'galerkin';  if abs(lg(2)-lg(3))>1e-9*max(1,abs(lg(3))),  kind = 'galerkin-unconverged';  end
    cs = addc(cs,sprintf('z%02d d%d [%g;%g]',k,d,a,b),P,kind,NaN,lg(3));
end
end

function cs = fam_H5()
% Multipliers m(s1,s2,s3) of total degree <= 2 on random boxes in 3
% variables, one 'sopvar' multiplier cell (ZL the Kronecker basis of degrees
% 0:2 per variable, first variable slowest; ZR degree 0): lam = min over the
% box, from a 41^3 grid refined by fminsearch (clamped to the box)
rng(1221);
v = {'s1','s2','s3'};    cs = [];
[E1,E2,E3] = ndgrid(0:2,0:2,0:2);   E = [E1(:),E2(:),E3(:)];
idx = 9*E(:,1) + 3*E(:,2) + E(:,3) + 1;         % Kronecker index, s1 slowest
keep = sum(E,2)<=2;
for k = 1:12
    lo = round(-3 + 6*rand(3,1),2);   w = round(0.3 + 2.7*rand(3,1),2);   dm = [lo, lo + w];
    c = zeros(27,1);    c(idx(keep)) = randn(nnz(keep),1);
    ev = @(Z) (Z(:,1).^(E(:,1)').*Z(:,2).^(E(:,2)').*Z(:,3).^(E(:,3)'))*c(idx);
    g = arrayfun(@(j) linspace(dm(j,1),dm(j,2),41),1:3,'UniformOutput',false);
    [X,Y,W] = ndgrid(g{:});     Z = [X(:),Y(:),W(:)];
    vv = ev(Z);     [lam,i0] = min(vv);
    f = @(z) ev(min(max(z(:)',dm(:,1)'),dm(:,2)'));
    [~,fv] = fminsearch(f,Z(i0,:),optimset('TolX',1e-12,'TolFun',1e-14,'MaxFunEvals',4000));   lam = min(lam,fv);
    prm = repmat({sparse(27,1)},3,3,3);     prm{1} = sparse(c);
    P = opvar({sopvar(prm,struct('in',{v},'out',{v}),{(0:2)',(0:2)',(0:2)'},{0,0,0},struct('in',dm,'out',dm),[1 1])});
    cs = addc(cs,sprintf('q%02d box %s',k,mat2str(dm)),P,'grid',lam,NaN);
end
end

function cs = fam_F1y()
% 400 more scalar multipliers, degree 1-10, random intervals farther from the
% origin (left end in [-5,5], length 0.2-4.2), exact minimum from the roots
rng(1401);  pvar s
cs = [];
for k = 1:400
    d = randi([1 10]);  c = randn(1,d+1);   a = round(-5 + 10*rand,2);    b = round(a + 0.2 + 4*rand,2);
    m = 0;  for j = 0:d,    m = m + c(j+1)*s^j;     end
    pc = fliplr(c);     r = roots(polyder(pc));
    r = real(r(abs(imag(r))<1e-12 & real(r)>a & real(r)<b));
    opvar P;    P.I = [a b];    P.R.R0 = m;
    cs = addc(cs,sprintf('y%03d d%d [%g;%g]',k,d,a,b),P,'exact',min(polyval(pc,[a; b; r])),NaN);
end
end

function cs = fam_G14()
% 60 multipliers m(s1,s2) of total degree 1-6 on random boxes (left ends in
% [-3,3], sides 0.3-3): lam from a 301^2 grid refined by fminsearch
rng(1402);  pvar s1 s2
cs = [];
for k = 1:60
    d = randi([1 6]);   lo = round(-3 + 6*rand(2,1),2);   w = round(0.3 + 2.7*rand(2,1),2);   dm = [lo, lo + w];
    m = 0*s1;   for i = 0:d,  for j = 0:d-i,  m = m + randn*s1^i*s2^j;   end,  end
    [X,Y] = meshgrid(linspace(dm(1,1),dm(1,2),301),linspace(dm(2,1),dm(2,2),301));
    v = pv_peval(m,{'s1','s2'},[X(:),Y(:)]);    [lam,i0] = min(v);
    f = @(z) pv_peval(m,{'s1','s2'},[min(max(z(1),dm(1,1)),dm(1,2)), min(max(z(2),dm(2,1)),dm(2,2))]);
    [~,fv] = fminsearch(f,[X(i0),Y(i0)],optimset('TolX',1e-12,'TolFun',1e-14));    lam = min(lam,fv);
    % a domain set first names the variables s1, s2
    opvar P;    P.I = dm;   P.R22{1,1} = m;
    cs = addc(cs,sprintf('w%02d d%d box %s',k,d,mat2str(dm)),P,'grid',lam,NaN);
end
end

function cs = fam_G15()
% 40 more tensor sums on random boxes, as G12 (rng 1403)
rng(1403);  cs = tsum_box(40);
end

function cs = tsum_box(n)
% The tensor sums of G12 on random boxes, N cases, from the current state
% of the random generator
pvar s s_dum s1 s1_dum s2 s2_dum
cs = [];
for k = 1:n
    alA = 0.5 + rand;   alB = 0.5 + rand;
    lo = round(-3 + 6*rand(2,1),2);   w = round(0.3 + 2.7*rand(2,1),2);   dm = [lo, lo + w];
    dA = randi([1 2]);  dB = randi([1 2]);
    cA = randn(1,(dA+1)*(dA+2)/2);    cB = randn(1,(dB+1)*(dB+2)/2);
    kA = cpoly2(cA,s,s_dum,dA);     kB = cpoly2(cB,s,s_dum,dB);
    opvar A;    A.I = dm(1,:);  A.R.R1 = kA;    A.R.R2 = pv_swap(kA,s,s_dum);   A.R.R0 = alA;
    opvar B;    B.I = dm(2,:);  B.R.R1 = kB;    B.R.R2 = pv_swap(kB,s,s_dum);   B.R.R0 = alB;
    la = pv_gal1d(A,[24 36 48]);    lb = pv_gal1d(B,[24 36 48]);
    kA1 = cpoly2(cA,s1,s1_dum,dA);  kB2 = cpoly2(cB,s2,s2_dum,dB);
    % a domain set first names the variables s1, s2
    opvar P;    P.I = dm;
    P.R22{1,1} = alA + alB;
    P.R22{2,1} = kA1;   P.R22{3,1} = pv_swap(kA1,s1,s1_dum);
    P.R22{1,2} = kB2;   P.R22{1,3} = pv_swap(kB2,s2,s2_dum);
    kind = 'galerkin';
    if abs(la(2)-la(3))>1e-9*max(1,abs(la(3))) || abs(lb(2)-lb(3))>1e-9*max(1,abs(lb(3))),  kind = 'galerkin-unconverged';  end
    cs = addc(cs,sprintf('tb%02d box %s',k,mat2str(dm)),P,kind,NaN,la(3)+lb(3));
end
end

function cs = fam_H6()
% I + cK_1 on L2 of random boxes in 3 variables, (K_1 u)(s) = int_{a1}^{s1}
% u(t,s2,s3) dt (the cell gamma = (2,1,1) of one 'sopvar' block, linear index
% 2, direction 1 fastest): the symmetric part I + (c/2) J_1, J_1 the integral
% over s1 (eigenvalue L1 on the functions constant in s1), so lam = 1 + c L1/2
% for c < 0; c from a target lam in [0.2,0.8]
rng(1222);
v = {'s1','s2','s3'};    cs = [];
for k = 1:2
    lo = round(-3 + 6*rand(3,1),2);   w = round(0.3 + 2.7*rand(3,1),2);   dm = [lo, lo + w];
    lt = 0.2 + 0.6*rand;    c = -2*(1 - lt)/w(1);
    prm = repmat({sparse(1,1)},3,3,3);  prm{1} = sparse(1);     prm{2} = sparse(c);
    P = opvar({sopvar(prm,struct('in',{v},'out',{v}),{0,0,0},{0,0,0},struct('in',dm,'out',dm),[1 1])});
    cs = addc(cs,sprintf('I%+.4gK1 box %s',c,mat2str(dm)),P,'exact',1 + c*w(1)/2,NaN);
end
end

function cs = fam_F6y()
% 200 more self-adjoint alpha I + K, kernel degree <= 4, on intervals with
% left end in [-5,5] and length 0.3-4 (Galerkin at N = 24, 36, 48)
rng(1404);  pvar s s_dum
cs = [];
for k = 1:200
    al = 0.2 + 2*rand;  d = randi([1 4]);   a = round(-5 + 10*rand,2);    b = round(a + 0.3 + 3.7*rand,2);
    k1 = rpoly2(s,s_dum,d);
    opvar P;    P.I = [a b];    P.R.R1 = k1;    P.R.R2 = pv_swap(k1,s,s_dum)';  P.R.R0 = al;
    lg = pv_gal1d(P,[24 36 48]);
    kind = 'galerkin';  if abs(lg(2)-lg(3))>1e-9*max(1,abs(lg(3))),  kind = 'galerkin-unconverged';  end
    cs = addc(cs,sprintf('v%03d d%d [%g;%g]',k,d,a,b),P,kind,NaN,lg(3));
end
end

function cs = fam_H7()
% I + cK_1 on L2 of 12 random 3-D boxes, as H6 (rng 1405), c of either sign:
% lam = min(1, 1 + c L1/2)
rng(1405);
v = {'s1','s2','s3'};    cs = [];
for k = 1:12
    lo = round(-3 + 6*rand(3,1),2);   w = round(0.3 + 2.7*rand(3,1),2);   dm = [lo, lo + w];
    c = round(-1.5 + 2.5*rand,3)*2/w(1);
    prm = repmat({sparse(1,1)},3,3,3);  prm{1} = sparse(1);     prm{2} = sparse(c);
    P = opvar({sopvar(prm,struct('in',{v},'out',{v}),{0,0,0},{0,0,0},struct('in',dm,'out',dm),[1 1])});
    cs = addc(cs,sprintf('I%+.4gK1 box %s',c,mat2str(dm)),P,'exact',min(1,1 + c*w(1)/2),NaN);
end
end

function cs = fam_H8()
% I + c1 K_1 + c2 K_2 + c3 K_3 on L2 of 12 random 3-D boxes, K_i the Volterra
% operator in s_i (cells gamma = e_i + 1: linear indices 2, 4, 10). The
% symmetric parts (c_i/2) J_i = (c_i L_i/2) Pi_i, Pi_i the projection onto the
% functions constant in s_i, commute, so lam = 1 + sum_i min(0, c_i L_i/2)
rng(1406);
v = {'s1','s2','s3'};    cs = [];
for k = 1:12
    lo = round(-3 + 6*rand(3,1),2);   w = round(0.3 + 2.7*rand(3,1),2);   dm = [lo, lo + w];
    c = round(-0.6 + 0.9*rand(3,1),3).*2./w;
    prm = repmat({sparse(1,1)},3,3,3);  prm{1} = sparse(1);
    prm{2} = sparse(c(1));  prm{4} = sparse(c(2));  prm{10} = sparse(c(3));
    P = opvar({sopvar(prm,struct('in',{v},'out',{v}),{0,0,0},{0,0,0},struct('in',dm,'out',dm),[1 1])});
    cs = addc(cs,sprintf('K123 %s box %s',mat2str(round(c',3)),mat2str(dm)),P,'exact',1 + sum(min(0,c.*w/2)),NaN);
end
end

function cs = fam_F12()
% I_2 + C (x) K on L2^2[a0,b0], K the Volterra operator, C symmetric 2 x 2:
% the symmetric part I + (1/2) C (x) J, so lam = min(1, 1 + lam_min(C) L/2)
rng(1407);  cs = [];
for k = 1:12
    a0 = round(-3 + 6*rand,2);  L = round(0.3 + 2.7*rand,2);    C = mkC(L);
    opvar K;    K.I = [a0 a0+L];    K.R.R1 = C;
    cs = addc(cs,sprintf('I+CK %d on [%g;%g]',k,a0,a0+L),eye_opvar(K) + K,'exact',min(1,1 + min(eig(C))*L/2),NaN);
end
end

function cs = fam_G16()
% I_2 + C (x) K_x on L2^2 of random boxes: lam = min(1, 1 + lam_min(C) L_x/2)
rng(1408);  cs = [];
for k = 1:12
    lo = round(-3 + 6*rand(2,1),2);   w = round(0.3 + 2.7*rand(2,1),2);   C = mkC(w(1));
    % a domain set first names the variables s1, s2
    opvar P;    P.I = [lo, lo + w];     P.R22{1,1} = eye(2);    P.R22{2,1} = C;
    cs = addc(cs,sprintf('I+CKx %d box %s',k,mat2str([lo, lo + w])),P,'exact',min(1,1 + min(eig(C))*w(1)/2),NaN);
end
end

function cs = fam_H9()
% I_2 + C (x) K_1 on L2^2 of random 3-D boxes (cells 1 and 2 of one
% 'sopvar' block, dims [2 2]): lam = min(1, 1 + lam_min(C) L1/2)
rng(1409);  v = {'s1','s2','s3'};    cs = [];
for k = 1:12
    lo = round(-3 + 6*rand(3,1),2);   w = round(0.3 + 2.7*rand(3,1),2);   dm = [lo, lo + w];  C = mkC(w(1));
    prm = repmat({sparse(2,2)},3,3,3);  prm{1} = speye(2);  prm{2} = sparse(C);
    P = opvar({sopvar(prm,struct('in',{v},'out',{v}),{0,0,0},{0,0,0},struct('in',dm,'out',dm),[2 2])});
    cs = addc(cs,sprintf('I+CK1 %d box %s',k,mat2str(dm)),P,'exact',min(1,1 + min(eig(C))*w(1)/2),NaN);
end
end

function C = mkC(L)
% Symmetric 2 x 2 with lam_min(C) L/2 in [-0.8, 0.4]
B = randn(2);   C = (B + B')/2;  C = C/max(abs(eig(C)));
t = -0.8 + 1.2*rand;    C = C - (min(eig(C)) - 2*t/L)*eye(2);
end

function cs = boxJ(n,nv)
vars = arrayfun(@(k) sprintf('s%d',k),1:nv,'UniformOutput',false);
cs = [];
for k = 1:n
    p = round(2*randn,3);   a = round(randn,3);
    lo = round(-3 + 6*rand(nv,1),2);    w = round(0.3 + 2.7*rand(nv,1),2);   dm = [lo, lo + w];
    L = prod(w);    lam = min(1,min(eig([p a*sqrt(L); a*sqrt(L) 1])));
    nm = sprintf('p %g a %g box %s',p,a,mat2str(dm));
    cs = addc(cs,nm,mixedJ(p,a,vars,dm),'exact',lam,NaN);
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

function P = mixedJ(p,a,vars,dm)
% [p, a int; a, I] on R x L2 of the box DM (default the unit box) in VARS
nv = numel(vars);   if nargin<4,    dm = repmat([0 1],nv,1);    end
Q1 = int2opvar(a,struct('in',{vars},'out',{{}}),struct('in',dm,'out',zeros(0,2)));
Q2 = int2opvar(a,struct('in',{{}},'out',{vars}),struct('in',zeros(0,2),'out',dm));
E1 = eye_opvar(1,{{}},zeros(0,2));
I = eye_opvar(int2opvar(1,vars,dm));
P = [p*E1, Q1; Q2, I];
end
