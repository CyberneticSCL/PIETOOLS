
clear
clear stateNameGenerator

pvar s1 s2 t
dom = [0,1;0,1];
gam = 0;            % rotational inertia
alp = 0.3;

% % Consider the plate equation
% %     w_{tt} = -w_{xxxx} -2*w_{xxyy} -w_{yyyy} + alp*(w_{txx}+w_{tyy})
% % with Dirichlet and Neumann conditions along all boundaries
% % We consider two implementations

% % 1: Introduce u = [w_{t}; w]
w1 = pde_var(1,[s1;s2],dom,[4;4]);
w2 = pde_var(1,[s1;s2],dom,[4;4]);
PDE = [diff(w1,t)==-diff(w2,s1,4)-2*diff(w2,[s1;s2],[2;2])-diff(w2,s2,4)+alp*(diff(w1,s1,2)+diff(w1,s2,2));
       diff(w2,t)==w1;
       subs([w1;w2;diff([w1;w2],s1)],s1,dom(1,1))==0;
        subs([w1;w2;diff([w1;w2],s1)],s1,dom(1,2))==0;
        subs([w1;w2;diff([w1;w2],s2)],s2,dom(2,1))==0;
        subs([w1;w2;diff([w1;w2],s2)],s2,dom(2,2))==0];
PDE = initialize(PDE);
PIE = convert(PDE);

Top = PIE.T;
Aop = PIE.A;

% % 2: Introduce u = [w_{t}; w], impose only two BCs on w_{t}
% w1 = pde_var(1,[s1;s2],dom,[2;2]);
% w2 = pde_var(1,[s1;s2],dom,[4;4]);
% PDE = [diff(w1,t)==-diff(w2,s1,4)-2*diff(w2,[s1;s2],[2;2])-diff(w2,s2,4)+alp*(diff(w1,s1,2)+diff(w1,s2,2));
%        diff(w2,t)==w1;
%        subs([w1;w2;diff(w2,s1)],s1,dom(1,1))==0;
%         subs([w1;w2;diff(w2,s1)],s1,dom(1,2))==0;
%         subs([w1;w2;diff(w2,s2)],s2,dom(2,1))==0;
%         subs([w1;w2;diff(w2,s2)],s2,dom(2,2))==0];
% PDE = initialize(PDE);
% PIE = convert(PDE);

% % 2 Alternative: no BCs, only works if alpha=0;
% w1 = pde_var(1,[s1;s2],dom,[0;0]);
% w2 = pde_var(1,[s1;s2],dom,[4;4]);
% PDE = [diff(w1,t)==-diff(w2,s1,4)-2*diff(w2,[s1;s2],[2;2])-diff(w2,s2,4);
%        diff(w2,t)==w1;
%        subs([w2;diff(w2,s1)],s1,dom(1,1))==0;
%         subs([w2;diff(w2,s1)],s1,dom(1,2))==0;
%         subs([w2;diff(w2,s2)],s2,dom(2,1))==0;
%         subs([w2;diff(w2,s2)],s2,dom(2,2))==0];
% PDE = initialize(PDE);
% PIE = convert(PDE);

% % 2 Alternative: Construct the PIE more explicitly
% %     Let v1 = v1_{xxyy} and v2 = 
% %     Top*v1_{t} = v2
% %         v2_{t} = Aop1*v1 + Aop2*v2
% w1 = pde_var(1,[s1;s2],dom,[4;4]);
% PDE = [diff(w1,t)==-diff(w1,s1,4)-2*diff(w1,[s1;s2],[2;2])-diff(w1,s2,4);
%        subs([w1;diff(w1,s1)],s1,dom(1,1))==0;
%         subs([w1;diff(w1,s1)],s1,dom(1,2))==0;
%         subs([w1;diff(w1,s2)],s2,dom(2,1))==0;
%         subs([w1;diff(w1,s2)],s2,dom(2,2))==0];
% PDE = initialize(PDE);
% PIE = convert(PDE);
% 
% Top = PIE.T;
% Aop = PIE.A;
% Rop = diff(Top,s1,2,'pure') + diff(Top,s2,2,'pure');
% Iop = mat2opvar(eye(size(Top)),Top.dim,Top.vars,Top.I);
% 
% Tfull = blkdiag(Top,Iop);
% Afull = [0*Iop, Iop; Aop, alp*Rop];
% 
% PIE = pie_struct();
% PIE.T = Tfull;      PIE.A = Afull;
% PIE = initialize(PIE);

% % 3: Use v1 = w_{xxxxyyyy} and v2 = v1_{t}
% %         v1_{t} = v2
% %     Top*v2_{t} = Aop1*v1 + Aop2*v2
% w1 = pde_var(1,[s1;s2],dom,[4;4]);
% PDE = [diff(w1,t)==-diff(w1,s1,4)-2*diff(w1,[s1;s2],[2;2])-diff(w1,s2,4);
%        subs([w1;diff(w1,s1)],s1,dom(1,1))==0;
%         subs([w1;diff(w1,s1)],s1,dom(1,2))==0;
%         subs([w1;diff(w1,s2)],s2,dom(2,1))==0;
%         subs([w1;diff(w1,s2)],s2,dom(2,2))==0];
% PDE = initialize(PDE);
% PIE = convert(PDE);
% 
% Top = PIE.T;
% Aop = PIE.A;
% Rop = diff(Top,s1,2,'pure') + diff(Top,s2,2,'pure');
% Iop = mat2opvar(eye(size(Top)),Top.dim,Top.vars,Top.I);
% 
% Tfull = blkdiag(Iop,Top);
% Afull = [0*Iop, Iop; Aop, alp*Rop];
% 
% PIE = pie_struct();
% PIE.T = Tfull;      PIE.A = Afull;
% PIE = initialize(PIE);



% % % Test stability
settings = settings_PIETOOLS_stripped_2D_PIE2PDE_PlateEq_Top(1,'lpi_ineq');   % MMP, 12/03/2026: 'lpi_ineq' added (was (1))
settings.eppos = 1e-4*ones(4,1);            % Positivity of Lyapunov Function
settings.epneg = 0;

settings.sos_opts.solver = 'mosek';
settings.sos_opts.simplify = true;

N_bisect = 1;
epneg_list = zeros(1,N_bisect);
epneg_max = 12;
epneg_min = 7;
feas_list = zeros(1,N_bisect);
pinf_list = zeros(1,N_bisect);
dinf_list = zeros(1,N_bisect);
err_list = zeros(1,N_bisect);
time_list = zeros(1,N_bisect);
cpu_list = zeros(1,N_bisect);

feas_lim = 0.1;

epneg = 9;
epneg = 0;
for kk=1:N_bisect
    fprintf(2,['\n    Testing stability with kk=',num2str(kk),' eps=',num2str(epneg),'\n'])
    settings.epneg = epneg;
    % Test stability
    tic
    [prog, Qop, Dop, solve_val] = PIETOOLS_PIE2PDE_stability_2D_Top(PIE,settings);
    comp_time = toc;
    %Pop_sol = lpigetsol(prog_sol,Pop);
    
    % Check whether the problem was accurately solved.
    time_list(kk) = comp_time;
    cpu_list(kk) = prog_sol.solinfo.info.cpusec;
    feas_list(kk) = prog_sol.solinfo.info.feasratio;
    pinf_list(kk) = prog_sol.solinfo.info.pinf;
    dinf_list(kk) = prog_sol.solinfo.info.dinf;
    err_list(kk) = prog_sol.solinfo.info.numerr;
    % Update the decay rate accordingly.
    if pinf_list(kk) || dinf_list(kk) || err_list(kk)>1 || abs(1-feas_list(kk))>feas_lim
        disp(['    Unable to verify stability with rate alpha=',num2str(epneg)])
        epneg_max = epneg;
        %epneg = 0.5*(epneg+epneg_min);
    else
        disp(['    Stability was verified with rate alpha=',num2str(epneg)])
        epneg_min = epneg;
        %epneg = 0.5*(epneg+epneg_max);
    end
    epneg = 0.5*(epneg_max+epneg_min);
end
