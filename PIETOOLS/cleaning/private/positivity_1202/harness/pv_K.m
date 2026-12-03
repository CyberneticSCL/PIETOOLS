function pv_K(H,parts,tier)
% PV_K(H,PARTS,TIER) cost scaling of PIETOOLS_positivity on the export H:
% for each part, operators of growing size with a known least value lam,
% run at EP = lam - 1e-3*max(1,|lam|) (positive: certification and cost)
% and, where cheap, at lam + 1e-3*max(1,|lam|) (soundness). Rows (PV_CASE)
% to results/K_<part>_<tier>.csv, in increasing size so that the
% cumulative peak memory is that of the largest case so far.
%   'K1'  1-D: blkdiag of k copies of I - 0.9 pi^4 T'T (DD heat), k = 1,
%         2, 4, 8, 16: lam = 0.1;
%   'K2'  1-D: the same plus a constant symmetric coupling C with
%         ||C|| = 0.05 (lam in [0.05, 0.15]; Galerkin);
%   'K3'  1-D: multipliers of degree 2, 4, 6, 8, 10, 12 on [0,1] (exact);
%   'K4'  2-D: multipliers of degree 2-6 on [0,1]^2 (grid);
%   'K5'  2-D: tensor sums A (x) I + I (x) B with n x n blocks, n = 1, 2, 3
%         (Galerkin);
%   'K6'  3-D: I - 0.5 J on [0,1]^3 (lam 0.5);
%   'K8'  1-D on [0,2] and [1,3]: blkdiag of k = 1, 4, 16 copies of
%         I - 0.9 T'T/lmax, lmax = L^4/pi^4 (lam = 0.1);
%   'K9'  2-D on [0,2]x[1,2]: I - 0.9 T2'T2/lmax, lmax = (L1 L2)^4/pi^8
%         (lam = 0.1);
%   'K10' K9 on [0,1]^2 (lam = 0.1).
% MMP, 12/02/2026.
if nargin<3 || isempty(tier),   tier = 'light';     end
pv_setup(H);
st = lpisettings(tier);     st.sop.verbose = false;
here = fileparts(mfilename('fullpath'));
for p = parts
    part = p{1};    out = fullfile(pv_res(),sprintf('K_%s_%s.csv',part,tier));
    fprintf('\n######## %s (%s) %s\n',part,tier,char(datetime('now')));
    cs = feval(['k_',part]);
    for k = 1:numel(cs)
        c = cs(k);  ref = c.truth.lam;  if isnan(ref),  ref = c.truth.lam_gal;  end
        rows = pv_target(part,[c.name,' d-1e-3'],c.P,c.truth,ref - 1e-3*max(1,abs(ref)),st,tier);
        if c.both
            rows = [rows, pv_target(part,[c.name,' d+1e-3'],c.P,c.truth,ref + 1e-3*max(1,abs(ref)),st,tier)]; %#ok<AGROW>
        end
        pv_write(out,rows);
    end
    fprintf('######## %s done %s, peak %.2f GB\n',part,char(datetime('now')),pv_peak());
end
end

function cs = k_K1()
T = pv_heat(1,{'DD'});  TT = T'*T;  P0 = eye_opvar(TT) - 0.9*pi^4*TT;
cs = [];
for k = [1 2 4 8 16]
    P = P0;     for j = 2:k,    P = blkdiag(P,P0);  end
    cs = addc(cs,sprintf('k %d',k),P,'exact',0.1,NaN,k<=8);
end
end

function cs = k_K2()
% One L2[s1]^k space: (I - 0.9 pi^4 T'T) (x) I_k + C, C a constant
% symmetric coupling with ||C|| = 0.05, from the kernels of T'T (in s1,
% s1_dum; T'T has no multiplier); lam from Galerkin
rng(1302);
T = pv_heat(1,{'DD'});  TT = T'*T;
R1 = TT.R.R1;   R2 = TT.R.R2;   c = 0.9*pi^4;
cs = [];
for k = [2 4 8]
    B = randn(k);   C = (B+B')/2;   C = 0.05*C/norm(C);
    opvar P;    % kernels first: they name the variable s1
    P.R.R1 = -c*R1*eye(k);  P.R.R2 = -c*R2*eye(k);  P.R.R0 = eye(k) + C;
    lg = pv_gal1d(P,[24 36]);
    cs = addc(cs,sprintf('k %d coupled',k),P,'galerkin',NaN,lg(2),true);
end
end

function cs = k_K3()
rng(1303);  pvar s
cs = [];
for d = [2 4 6 8 10 12]
    c = randn(1,d+1);   m = 0;  for j = 0:d,    m = m + c(j+1)*s^j;   end
    pc = fliplr(c);     r = roots(polyder(pc));
    r = real(r(abs(imag(r))<1e-12 & real(r)>0 & real(r)<1));
    opvar P;    P.R.R0 = m;
    cs = addc(cs,sprintf('deg %d',d),P,'exact',min(polyval(pc,[0;1;r])),NaN,true);
end
end

function cs = k_K4()
rng(1304);  pvar x y
cs = [];
for d = 2:6
    m = 0;  for i = 0:d,  for j = 0:d-i,  m = m + randn*x^i*y^j;   end,  end
    [X,Y] = meshgrid(linspace(0,1,401));    v = pv_peval(m,{'x','y'},[X(:),Y(:)]);
    [lam,i0] = min(v);
    f = @(z) pv_peval(m,{'x','y'},min(max(z(:)',0),1));
    [~,fv] = fminsearch(f,[X(i0),Y(i0)],optimset('TolX',1e-12,'TolFun',1e-14));    lam = min(lam,fv);
    opvar P;    P.R22{1,1} = m;
    cs = addc(cs,sprintf('deg %d',d),P,'grid',lam,NaN,true);
end
end

function cs = k_K5()
% On L2^n[0,1]^2: P = A (x) I_y + I_x (x) (Bs (x) I_n), A = I_n + K_A on
% L2^n[x] with n x n kernels, Bs = 1 + K_b on L2[y] with a scalar kernel.
% The two terms commute, so lam(P) = lam(A) + lam(Bs).
rng(1305);  pvar x x_dum y y_dum
cs = [];
for n = 1:3
    kA = zeros(n)*x;
    for i = 1:n,  for j = 1:n,  kA(i,j) = rp2(x,x_dum,1);   end,  end
    kA2 = pv_swap(kA,x,x_dum)';
    % kernels first: a constant first write fixes the default variable s
    opvar A;    A.R.R1 = kA;    A.R.R2 = kA2;   A.R.R0 = eye(n);
    kb = rp2(y,y_dum,1);    kb2 = pv_swap(kb,y,y_dum);
    opvar Bs;   Bs.R.R1 = kb;   Bs.R.R2 = kb2;  Bs.R.R0 = 1;
    la = pv_gal1d(A,[24 36]);   lb = pv_gal1d(Bs,[24 36]);
    opvar P;    % register x, y and their dummies, then zero that kernel
    P.R22{2,2} = x*x_dum*y*y_dum*eye(n);    P.R22{2,2} = zeros(n);
    P.R22{1,1} = 2*eye(n);
    P.R22{2,1} = kA;            P.R22{3,1} = kA2;
    P.R22{1,2} = kb*eye(n);     P.R22{1,3} = kb2*eye(n);
    cs = addc(cs,sprintf('n %d',n),P,'galerkin',NaN,la(2)+lb(2),true);
end
end

function cs = k_K6()
J = int2opvar(1,{'s1','s2','s3'},repmat([0 1],3,1));
cs = addc([],'I-0.5J3',eye_opvar(J)-0.5*J,'exact',0.5,NaN,false);
end

function cs = k_K8()
% 1-D on [0,2] and [1,3]: blkdiag of k copies of I - 0.9 T'T/lmax, T of the
% DD heat equation on an interval of length L, lmax = L^4/pi^4: lam = 0.1
cs = [];
for dm = {[0 2],[1 3]}
    T = pv_heat(1,{'DD'},dm{1});  TT = T'*T;  L = diff(dm{1});
    P0 = eye_opvar(TT) - 0.9*pi^4/L^4*TT;
    for k = [1 4 16]
        P = P0;     for j = 2:k,    P = blkdiag(P,P0);  end
        cs = addc(cs,sprintf('k %d on %s',k,mat2str(dm{1})),P,'exact',0.1,NaN,k<=4);
    end
end
end

function cs = k_K9()
% 2-D on [0,2]x[1,2]: I - 0.9 T2'T2/lmax, T2 = T_2 T_1 of the DD heat
% equation, lmax = (L1 L2)^4/pi^8: lam = 0.1
dm = [0 2;1 2];     T = pv_heat(2,{'DD','DD'},dm);  TT = T'*T;
P = eye_opvar(TT) - 0.9*pi^8/prod(diff(dm,1,2))^4*TT;
cs = addc([],'I-0.9T2''T2/lmax on [0,2]x[1,2]',P,'exact',0.1,NaN,true);
end

function cs = k_K10()
% K9 on the unit square: I - 0.9 T2'T2/lmax, lmax = 1/pi^8 (lam = 0.1); the
% rescaled K9 is the same operator
T = pv_heat(2,{'DD','DD'});  TT = T'*T;
P = eye_opvar(TT) - 0.9*pi^8*TT;
cs = addc([],'I-0.9T2''T2/lmax on [0,1]^2',P,'exact',0.1,NaN,true);
end

function cs = addc(cs,name,P,kind,lam,lamg,both)
c = struct('name',name,'P',P,'truth',struct('kind',kind,'lam',lam,'lam_gal',lamg),'both',both);
if isempty(cs),     cs = c;     else,   cs(end+1) = c;  end
end

function q = rp2(s,t,d)
q = 0*s;
for i = 0:d,  for j = 0:d-i,  q = q + randn*s^i*t^j;   end,  end
end
