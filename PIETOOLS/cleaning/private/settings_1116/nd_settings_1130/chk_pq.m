function chk_pq(label)
% CHK_PQ(LABEL) solves one synthesis case in one form and prints the size,
% time and peak working set of this MATLAB process (12/01/2026), for the
% cost of 'Q' against 'P' where both apply. LABEL = '<plant>_<form>':
% plant a_est, a_ctl (the plant (a) of test_executives), dndn_est (the 2-D
% DNDN edge observer, shipped st); form P or Q. Row PQ in the output.
root = 'C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS';
if isempty(which('poslpivar')),  run(fullfile(root,'pietools_path_update.m'));  end
warning('off','sopvar:noncanonicalMultiplier');   warning('off','sdopvar:noncanonicalMultiplier');
parts = strsplit(label,'_');    plant = [parts{1} '_' parts{2}];    form = parts{3};
pvar s t
clear stateNameGenerator
if startsWith(plant,'a_')
    x = pde_var(1,s,[0,1]);     w = pde_var('in',1);     u = pde_var('control',1);
    y = pde_var('sense',1);     z = pde_var('out',2);
    PDE = [diff(x,t,1)==diff(x,s,2)+0.5*pi^2*x+(s*(1-s))*w+u;
           z==[int(x,s,[0,1]); u];     y==int(x,s,[0,1]);   subs(x,s,0)==0;  subs(x,s,1)==0];
    st = lpisettings('light');
else
    [PDE,st] = PIETOOLS_PDE_Ex_2D_ReactionDiffusion_DNDN_EdgeObserve(0,{});
end
PIE = convert_PIETOOLS_PDE(PDE);    st.sop.verbose = false;
t0 = tic;
if endsWith(plant,'est'),   [~,G,g,~,~,info] = PIETOOLS_Hinf_estimator(PIE,st,form);
else,                       [~,G,g,~,~,info] = PIETOOLS_Hinf_control(PIE,st,form);    end
ts = toc(t0);   h = info.hist(end);
p = System.Diagnostics.Process.GetCurrentProcess();   p.Refresh();
fprintf('PQ %s: %s, gamma %.8g, eta %.2g, nx %d, m %d, %.1f s, peak working set %.2f GB, gain %s\n', ...
    label,info.status,g,h.eta,info.shape.nx,info.shape.m,ts,double(p.PeakWorkingSet64)/2^30,class(G));
end
