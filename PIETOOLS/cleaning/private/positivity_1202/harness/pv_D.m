function pv_D(H,systems,tier)
% PV_D(H,SYSTEMS,TIER) phase D of PLAN.md on the export H: for each system
% in SYSTEMS (cellstr of 'S1'..'S11'), the PIE from pde_var/convert (or a
% DDE struct), and the cases
%   T'T at EP = 0 (positive), -T'T (lam <= -lam_max), I - c T'T with
%   c = kappa/lam_max for kappa = 0.9, 1.1 (lam <= 1 - kappa), lam_max the
%   Galerkin value (a lower bound on the largest eigenvalue, so 1 - kappa
%   bounds lam from above);
%   the Lyapunov operator P of PIETOOLS_stability(PIE,st,'P'), certified
%   there as P >= eppos I: here at EP = eppos/2 (expected certified) and,
%   in 1-D, at EP = lam_gal(P) + 0.01 max(1,|lam_gal|) (must not certify);
%   lam_gal(P) >= eppos checks the stability executive itself.
% Rows appended to results/D_<system>_<tier>.csv.
% MMP, 12/02/2026.
if nargin<3 || isempty(tier),   tier = 'light';     end
pv_setup(H);
st = lpisettings(tier);     st.sop.verbose = false;
here = fileparts(mfilename('fullpath'));
for p = systems
    sy = p{1};
    fprintf('\n######## %s (%s) %s\n',sy,tier,char(datetime('now')));
    [PIE,desc] = feval(['sys_',sy]);
    out = fullfile(pv_res(),sprintf('D_%s_%s.csv',sy,tier));
    nv = numel(PIE.T.vars);
    T = PIE.T;  TT = T'*T;  I = eye_opvar(TT);
    rows = [];
    % T'T and its reflections
    if nv<=1
        lmin = pv_gal1d(TT,[24 36]);    lmax = -pv_gal1d(-TT,[24 36]);
        fprintf('  %s: %s; Galerkin lam(T''T) in [%.6g, %.6g]\n',sy,desc,lmin(2),lmax(2));
        rows = [rows, pv_case(sy,'T''T',TT,0,tru('galerkin',NaN,lmin(2)),st,tier)];
        rows = [rows, pv_case(sy,'-T''T',-TT,0,tru('galerkin',NaN,-lmax(2)),st,tier)];
        for kap = [0.9 1.1]
            rows = [rows, pv_case(sy,sprintf('I-%gT''T/lmax',kap),I - (kap/lmax(2))*TT,0, ...
                                  tru('galerkin',NaN,1-kap),st,tier)]; %#ok<AGROW>
        end
    else
        fprintf('  %s: %s (no Galerkin in %d variables)\n',sy,desc,nv);
        rows = [rows, pv_case(sy,'T''T',TT,0,tru('none',NaN,NaN),st,tier)];
        rows = [rows, pv_case(sy,'-T''T',-TT,0,tru('none',NaN,NaN),st,tier)];
    end
    pv_write(out,rows);     rows = [];
    % The Lyapunov operator of the stability executive
    try
        t0 = tic;   [~,Ply,ist] = PIETOOLS_stability(PIE,st,'P');   ts = toc(t0);
        fprintf('  %s: PIETOOLS_stability ''P'': %s, certified %d, %.1f s\n',sy,ist.status,ist.certified,ts);
        if ist.certified && ~isempty(Ply)
            ep0 = st.eppos;
            lg = NaN;
            if nv<=1
                lg = pv_gal1d(Ply,[24 36]);     lg = lg(2);
                fprintf('  %s: Galerkin lam(P) %.6g vs eppos %g -> %s\n',sy,lg,ep0, ...
                        tern(lg>=ep0*(1-1e-6),'P >= eppos holds on the subspace','P >= eppos FAILS on the subspace'));
            end
            rows = [rows, pv_case(sy,'Lyap P, eppos/2',Ply,ep0/2,tru(tern(nv<=1,'galerkin','none'),NaN,lg),st,tier)];
            if nv<=1
                rows = [rows, pv_case(sy,'Lyap P, above lam',Ply,lg+0.01*max(1,abs(lg)),tru('galerkin',NaN,lg),st,tier)];
            end
        end
    catch ME
        fprintf('  %s: stability executive error: %s\n',sy,ME.message);
    end
    pv_write(out,rows);
    fprintf('######## %s done %s, peak %.2f GB\n',sy,char(datetime('now')),pv_peak());
end
end

function t = tru(kind,lam,lamg),  t = struct('kind',kind,'lam',lam,'lam_gal',lamg);    end
function v = tern(c,a,b),  if c,  v = a;  else,  v = b;  end,  end

%% Systems
function [PIE,d] = sys_S1()
d = 'u_t = u_ss + 5u, u(0) = u(1) = 0';
pvar t s
u = pde_var('state',1,s,[0 1]);
PDE = [diff(u,t)==diff(u,s,2)+5*u; subs(u,s,0)==0; subs(u,s,1)==0];
evalc('PIE = convert(PDE,''pie'');');
end

function [PIE,d] = sys_S2()
d = 'u_t = u_ss + 2u, u(0) = 0, u_s(1) = 0';
pvar t s
u = pde_var('state',1,s,[0 1]);
PDE = [diff(u,t)==diff(u,s,2)+2*u; subs(u,s,0)==0; subs(diff(u,s),s,1)==0];
evalc('PIE = convert(PDE,''pie'');');
end

function [PIE,d] = sys_S3()
d = 'DEMO1: ODE x and 2-state transport phi, x in the boundary condition';
pvar t s
x = pde_var('state',1,[],[]);       phi = pde_var('state',2,s,[0,1]);
c = 1;  b = .01;
PDE = [diff(x,t,1)==-x;
       diff(phi,t,1)==[0 1; c 0]*diff(phi,s,1)+[0 0;0 -b]*phi;
       [0 1]*subs(phi,s,0)==0;
       [1 0]*subs(phi,s,1)==x];
evalc('PIE = convert(PDE,''pie'');');
end

function [PIE,d] = sys_S4()
d = 'u_t = u_ss, u(0) = 0, u(1) = x; x_t = -2x + u_s(1)';
pvar t s
x = pde_var('state',1,[],[]);       u = pde_var('state',1,s,[0 1]);
PDE = [diff(x,t)==-2*x + subs(diff(u,s),s,1);
       diff(u,t)==diff(u,s,2);
       subs(u,s,0)==0;
       subs(u,s,1)==x];
evalc('PIE = convert(PDE,''pie'');');
end

function [PIE,d] = sys_S5()
d = 'DDE x''(t) = -2x(t) + x(t-1)';
DDE = struct('A0',-2,'Ai',{{1}},'tau',1);
evalc('PIE = convert_PIETOOLS_DDE(DDE,''pie'');');
end

function [PIE,d] = sys_S6()
d = 'DDE 2 states, two delays';
DDE = struct('A0',[-1.5 0;0.5 -1],'Ai',{{[0.3 0;0 0.2],[0 0.1;0.1 0]}},'tau',[0.5 1]);
evalc('PIE = convert_PIETOOLS_DDE(DDE,''pie'');');
end

function [PIE,d] = sys_S7()
d = '2-D u_t = u_xx + u_yy + 5u, Dirichlet';
pvar t x y
u = pde_var('state',1,[x;y],[0 1;0 1]);
PDE = [diff(u,t)==diff(u,x,2)+diff(u,y,2)+5*u;
       subs(u,x,0)==0; subs(u,x,1)==0; subs(u,y,0)==0; subs(u,y,1)==0];
evalc('PIE = convert(PDE,''pie'');');
end

function [PIE,d] = sys_S8()
% On [0,2]: -u_ss has least Dirichlet eigenvalue pi^2/4 = 2.47 > 2
d = 'u_t = u_ss + 2u on [0,2], u(0) = u(2) = 0';
pvar t s
u = pde_var('state',1,s,[0 2]);
PDE = [diff(u,t)==diff(u,s,2)+2*u; subs(u,s,0)==0; subs(u,s,2)==0];
evalc('PIE = convert(PDE,''pie'');');
end

function [PIE,d] = sys_S9()
% On [1,3]: u = sin(k(s-1)), tan(2k) = -k, k ~ 1.15, so -u_ss has least
% eigenvalue ~1.32 > 1
d = 'u_t = u_ss + u on [1,3], u(1) = 0, u_s(3) + u(3) = 0';
pvar t s
u = pde_var('state',1,s,[1 3]);
PDE = [diff(u,t)==diff(u,s,2)+u; subs(u,s,1)==0; subs(diff(u,s),s,3)+subs(u,s,3)==0];
evalc('PIE = convert(PDE,''pie'');');
end

function [PIE,d] = sys_S10()
% On [0,2]x[1,2]: least Dirichlet eigenvalue pi^2/4 + pi^2 = 12.3 > 5
d = '2-D u_t = u_xx + u_yy + 5u on [0,2]x[1,2], Dirichlet';
pvar t x y
u = pde_var('state',1,[x;y],[0 2;1 2]);
PDE = [diff(u,t)==diff(u,x,2)+diff(u,y,2)+5*u;
       subs(u,x,0)==0; subs(u,x,2)==0; subs(u,y,1)==0; subs(u,y,2)==0];
evalc('PIE = convert(PDE,''pie'');');
end

function [PIE,d] = sys_S11()
% On [0,10]: -u_ss has least Dirichlet eigenvalue pi^2/100 = 0.0987 > 0.05
d = 'u_t = u_ss + 0.05u on [0,10], u(0) = u(10) = 0';
pvar t s
u = pde_var('state',1,s,[0 10]);
PDE = [diff(u,t)==diff(u,s,2)+0.05*u; subs(u,s,0)==0; subs(u,s,10)==0];
evalc('PIE = convert(PDE,''pie'');');
end
