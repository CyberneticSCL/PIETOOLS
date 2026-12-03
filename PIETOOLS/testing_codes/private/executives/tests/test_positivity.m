function R = test_positivity(parts)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% R = TEST_POSITIVITY(PARTS) checks PIETOOLS_positivity against operators
% whose least spectral value is known, in the 'light' tier (the default of
% the executive); errors at the first failed check.
%   '1d'  on L2[0,1] (with R^1 in (9), (10)); T the PIE operator of the heat
%         equation u_t = u_ss, u(0) = u(1) = 0, so that T'*T has largest
%         eigenvalue 1/pi^4; K the Volterra operator (K x)(s) = int_0^s x,
%         so that (K + K')/2 = J/2, J x = int_0^1 x (eigenvalue 1 on the
%         constants, 0 on their complement):
%           (1) 1+s, EP 0.5          positive, certified
%           (2) 1+s, EP 1.5          refuted (inf 1)
%           (3) T'*T, EP 0           positive (certification recorded)
%           (4) -T'*T                refuted, lam = -1/pi^4
%           (5) I - 0.9*pi^4*T'*T    positive, lam = 0.1 (certification
%                                    recorded)
%           (6) I - 1.1*pi^4*T'*T    refuted, lam = -0.1
%           (7) I + K, EP 0.9        not self-adjoint; symmetric part
%                                    I + J/2: certified, lam = 1
%           (8) I - 3K               symmetric part I - 1.5 J: refuted,
%                                    lam = -0.5
%           (9) [1, a*int; a, I], a = 0.9, EP 0.05   lam = 1-|a|: certified
%          (10) the same, a = 1.1    refuted, lam = -0.1
%          (11) the matrix [2 1; 1 3] (no spatial variable), lam =
%               (5-sqrt(5))/2: certified at lam - 0.05, refuted at lam + 0.05
%          (12) a 'dopvar', a non-square operator, EP < 0: the errors
%          (20), (21) (s-2.5)^2+0.1 on [2,3], inf 0.1: certified at EP
%               0.05, refuted at EP 0.15; (22) (s-100.5)^2+0.1 on
%               [100,101], EP 0.05, certified (the LPI is posed on [0,1])
%   '2d'  on L2[0,1]^2, no witness (lam NaN): (13) multiplier 1+x*y, EP 0.5
%         certified; (14) 1-2*x*y not certified (inf -1); T2 the PIE
%         operator of the 2-D heat equation, Dirichlet: (15) T2'*T2
%         (certification recorded), (16) -T2'*T2 not certified,
%         (17) I + T2'*T2, EP 0.5 (certification recorded); on
%         [2,3]x[3,5], (s1-2.5)^2+(s2-4)^2+0.1, inf 0.1: (23) certified at EP
%         0.05, (24) not certified at EP 0.15
%   '3d'  on L2[0,1]^3, J the integral over the cube (eigenvalue 1 on the
%         constants, 0 on their complement): (18) I - 0.5 J, EP 0.25
%         (lam 0.5; certification recorded), (19) I - 1.5 J not certified
%         (lam -0.5). Each certificate holds about 1.9 M decision variables
%         in the light tier: minutes per case.
% Every case also checks the certificate: a certified case has res <= 1e-6
% and a solved Pop, margin = ep_posed - B >= EP - 1e-6 max(1,S); an
% uncertified one no Pop. A non-positive operator certified is a
% soundness failure; a positive one not certified is a limit of the
% degrees (recorded, asserted only for (1), (7), (9), (11), (13), (20),
% (22), (23)).
%
% INPUT
% - parts:  (optional) cellstr, a subset of {'1d','2d','3d'} (default
%           {'1d','2d'}: '3d' takes minutes per case).
% OUTPUT
% - R:      'struct' array, one entry per case: name, ep, certified,
%           refuted, lam, lam_exact, status, ndv (decision variables), m
%           (SDP rows), t (seconds), peakGB (peak working set of MATLAB
%           after the case, GB).
%
% PIETOOLS - test_positivity
%
% If you modify this code, document all changes carefully and include date
% authorship, and a brief description of modifications
%
% Initial coding MMP, 12/02/2026
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
if nargin<1 || isempty(parts),  parts = {'1d','2d'};    end
R = struct('name',{},'ep',{},'certified',{},'refuted',{},'lam',{},'lam_exact',{}, ...
           'status',{},'ndv',{},'m',{},'t',{},'peakGB',{},'selfadjoint',{});
warning('off','opvar:opvarField');      % the 2025 field syntax builds (1),(7)-(14)

if any(strcmp(parts,'1d'))
    pvar s
    % (1), (2): the multiplier 1+s, inf 1
    M1 = opvar1d_mult(1+s);
    R = run(R,'(1) 1+s',M1,0.5,true,false,NaN);
    R = run(R,'(2) 1+s',M1,1.5,false,true,NaN);
    % (3)-(6): T'*T of the heat equation, largest eigenvalue 1/pi^4
    TT = heat_T(1);     TT = TT'*TT;    I = eye_opvar(TT);
    R = run(R,'(3) T''T',TT,0,[],false,NaN);
    R = run(R,'(4) -T''T',-TT,0,false,true,-1/pi^4);
    R = run(R,'(5) I-0.9pi^4 T''T',I-0.9*pi^4*TT,0,[],false,0.1);
    R = run(R,'(6) I-1.1pi^4 T''T',I-1.1*pi^4*TT,0,false,true,-0.1);
    % (7), (8): I + c K, K the Volterra operator; symmetric part I + (c/2) J
    opvar K;    K.R.R1 = 1;     IK = eye_opvar(K);
    R = run(R,'(7) I+K',IK+K,0.9,true,false,1);
    chk(~R(end).selfadjoint,'(7) I+K reported self-adjoint');
    R = run(R,'(8) I-3K',IK-3*K,0,false,true,-0.5);
    % (9), (10): R x L2[0,1], z^2 + 2a z int x + ||x||^2, least value 1-|a|
    R = run(R,'(9) mixed a=0.9',mixed(0.9),0.05,true,false,0.1);
    R = run(R,'(10) mixed a=1.1',mixed(1.1),0,false,true,-0.1);
    % (11): a matrix, no spatial variable; the witness is its eigenvalue
    opvar A;    A.P = [2 1;1 3];    la = (5-sqrt(5))/2;
    R = run(R,'(11) matrix',A,la-0.05,true,false,la);
    R = run(R,'(11) matrix',A,la+0.05,false,true,la);
    % (20)-(22): multipliers on intervals away from the origin, inf 0.1
    opvar M4;   M4.I = [2 3];       M4.R.R0 = (s-2.5)^2 + 0.1;
    R = run(R,'(20) (s-2.5)^2+0.1',M4,0.05,true,false,NaN);
    R = run(R,'(21) (s-2.5)^2+0.1',M4,0.15,false,true,NaN);
    opvar M5;   M5.I = [100 101];   M5.R.R0 = (s-100.5)^2 + 0.1;
    R = run(R,'(22) (s-100.5)^2+0.1',M5,0.05,true,false,NaN);
    % (12) the input checks
    dopvar D;   %#ok<NASGU>
    chk(strcmp(raised(@() PIETOOLS_positivity(D)),'PIETOOLS_positivity:class'),'(12) a dopvar was accepted');
    opvar Q;    Q.Q2 = 1;
    chk(strcmp(raised(@() PIETOOLS_positivity(Q)),'PIETOOLS_positivity:square'),'(12) a non-square operator was accepted');
    chk(strcmp(raised(@() PIETOOLS_positivity(M1,[],-1)),'PIETOOLS_positivity:ep'),'(12) EP < 0 was accepted');
    fprintf('  passed: (12) the input checks\n');
end

if any(strcmp(parts,'2d'))
    pvar x y
    % (13), (14): multipliers on L2[0,1]^2, inf 1 and -1
    opvar M2;   M2.R22{1,1} = 1+x*y;
    R = run(R,'(13) 1+xy',M2,0.5,true,false,NaN);
    opvar M3;   M3.R22{1,1} = 1-2*x*y;
    R = run(R,'(14) 1-2xy',M3,0,false,false,NaN);
    % (15)-(17): the 2-D heat operator
    T2 = heat_T(2);     TT2 = T2'*T2;
    R = run(R,'(15) T2''T2',TT2,0,[],false,NaN);
    R = run(R,'(16) -T2''T2',-TT2,0,false,false,NaN);
    R = run(R,'(17) I+T2''T2',eye_opvar(TT2)+TT2,0.5,[],false,NaN);
    % (23), (24): a multiplier on [2,3]x[3,5], inf 0.1 (a domain set first
    % names the variables s1, s2)
    pvar s1 s2
    opvar M6;   M6.I = [2 3;3 5];   M6.R22{1,1} = (s1-2.5)^2 + (s2-4)^2 + 0.1;
    R = run(R,'(23) box [2,3]x[3,5]',M6,0.05,true,false,NaN);
    R = run(R,'(24) box [2,3]x[3,5]',M6,0.15,false,false,NaN);
end

if any(strcmp(parts,'3d'))
    % (18), (19): I - cJ on L2[0,1]^3, lam = 1 - c
    J = int2opvar(1,{'s1','s2','s3'},repmat([0 1],3,1));     I3 = eye_opvar(J);
    R = run(R,'(18) I-0.5J',I3-0.5*J,0.25,[],false,NaN);
    R = run(R,'(19) I-1.5J',I3-1.5*J,0,false,false,NaN);
end

% Summary
fprintf('\n%-22s %5s %4s %4s %11s %11s %-11s %7s %7s %8s %7s\n','case','ep','cert','ref', ...
        'lam','exact','status','ndv','m','t (s)','peak GB');
for k = 1:numel(R)
    r = R(k);
    fprintf('%-22s %5g %4d %4d %11.4g %11.4g %-11s %7d %7d %8.1f %7.2f\n',r.name,r.ep, ...
            r.certified,r.refuted,r.lam,r.lam_exact,r.status,r.ndv,r.m,r.t,r.peakGB);
end
fprintf('test_positivity: %d cases passed\n',numel(R));
end

function R = run(R,name,P,ep,cert,ref,lamx)
% Run the executive on P at margin EP and check: CERT true/false the
% expected certification ([] recorded only), REF the expected refutation,
% LAMX the exact least Rayleigh quotient on the witness subspace (NaN: not
% checked).
fprintf('\n##### %s, EP %g\n',name,ep);
t0 = tic;   [~,info] = PIETOOLS_positivity(P,[],ep);    t = toc(t0);
R(end+1) = struct('name',name,'ep',ep,'certified',info.certified,'refuted',info.refuted, ...
           'lam',info.lam,'lam_exact',lamx,'status',info.status,'ndv',info.shape.ndv, ...
           'm',info.shape.m,'t',t,'peakGB',peak_gb(),'selfadjoint',info.selfadjoint);
% A certified non-positive operator is unsound; a refuted positive one too
if ~isempty(cert)
    chk(info.certified==cert,sprintf('%s: certified %d, expected %d',name,info.certified,cert));
end
chk(info.refuted==ref,sprintf('%s: refuted %d, expected %d',name,info.refuted,ref));
chk(~(info.certified && info.refuted),sprintf('%s: certified and refuted',name));
% The certificate: solved and matching Pe when certified, absent otherwise
if info.certified
    chk(info.res<=1e-6 && isa(info.Pop,'opvar'),sprintf('%s: certified with res %.3g',name,info.res));
    if ~isnan(info.B)       % the proven margin
        chk(abs(info.margin-(info.ep_posed-info.B))<=1e-12*max(1,info.ep_posed) && ...
            info.margin>=ep-1e-6*max(1,info.S),sprintf('%s: certified with margin %.6g, B %.3g, S %.3g', ...
            name,info.margin,info.B,info.S));
    end
else
    chk(isempty(info.Pop),sprintf('%s: a certificate returned while not certified',name));
end
if ~isnan(lamx)
    chk(abs(info.lam-lamx)<=1e-8*max(1,abs(lamx)),sprintf('%s: lam %.12g, exact %.12g',name,info.lam,lamx));
end
fprintf('  passed: %s (certified %d, refuted %d, lam %.6g)\n',name,info.certified,info.refuted,info.lam);
end

function P = opvar1d_mult(m)
% The multiplier by the polynomial M on L2[0,1]
opvar P;    P.R.R0 = m;
end

function P = mixed(a)
% [1, a*int_0^1; a, I] on R x L2[0,1]
opvar P;    P.P = 1;    P.Q1 = a;   P.Q2 = a;   P.R.R0 = 1;
end

function T = heat_T(N)
% T of the PIE of u_t = sum_i u_{s_i s_i} on [0,1]^N, u = 0 on the
% boundary (fundamental state u_{s_1 s_1 ... s_N s_N}, T = T_N ... T_1)
pvar t s1 s2 s3
sv = [s1;s2;s3];    X = sv(1:N);    dom = repmat([0 1],N,1);
u = pde_var('state',1,X,dom);
rhs = diff(u,X(1),2);
for i = 2:N,    rhs = rhs + diff(u,X(i),2);     end
PDE = diff(u,t)==rhs;
for i = 1:N,    PDE = [PDE; subs(u,X(i),0)==0; subs(u,X(i),1)==0];   end %#ok<AGROW>
evalc('PIE = convert(PDE,''pie'');');
T = PIE.T;
end

function g = peak_gb()
% Peak working set of this MATLAB process, GB
g = NaN;
try
    p = System.Diagnostics.Process.GetCurrentProcess();
    g = double(p.PeakWorkingSet64)/2^30;
catch
end
end

function id = raised(f)
% The identifier of the error F raises ('' if none)
id = '';
try,  f();  catch err,  id = err.identifier;  end
end

function chk(c,msg)
if ~c,  error('test_positivity:fail','test_positivity: %s',msg);  end
end
