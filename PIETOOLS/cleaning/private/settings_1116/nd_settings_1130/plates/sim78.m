% sim78: observer check of example 78 (12/01/2026). The gain L of
% PIETOOLS_Hinf_estimator on the example PIE (its st), the observer loop by
% closedLoopPIE(PIE,L,'observer') (state [x; xhat], outputs [z; zhat]), and
% PIESIM under w(t) = sin(om0*t), om0 = 19.739, zero initial state; the
% steady amplitude of z - zhat over t in [tf-2, tf] estimates |E(i om0)|
% (certified ||E|| <= 0.0054049; L = 0 gives |G_z(i om0)| = 0.01349).
% closedLoopPIE returns the state table without the differentiability
% orders in two variables (PIESIM then stops in PIESIM_discretize_icf_2D);
% the orders of the plant are copied into it here.
root = 'C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS';
here = fileparts(mfilename('fullpath'));
cd(root); pietools_path_update;
diary(fullfile(here,'sim78_diary.log'));
[PDE_t,stg] = PIETOOLS_PDE_Ex_2D_Plate_Eq_with_Observed_Output(0,{});
PDE = initialize_PIETOOLS_PDE(PDE_t,true);   PIE = convert_PIETOOLS_PDE(PDE);
t0 = tic;   [prog,L,gam,~,~,info] = PIETOOLS_Hinf_estimator(PIE,stg);
fprintf('SIM78 synthesis: %s, gam %.8g, %.1f s\n',info.status,gam,toc(t0));
save(fullfile(here,'sim78_L.mat'),'L','gam');
PIEcl = closedLoopPIE(PIE,L,'observer');
disp(PIE.x_tab);  disp(PIEcl.x_tab);
PIEcl.x_tab(:,5:6) = repmat(PIE.x_tab(:,5:6),2,1);
syms st real          % PIESIM reads the time variable st
om0 = 19.739;
uinput.w = sin(om0*st);
opts.plot = 'no';   opts.N = 8;   opts.tf = 8;   opts.dt = 1e-3;
try
    [sol,~] = PIESIM(PIEcl,opts,uinput);
    tv = sol.timedep.dtime;   zz = sol.timedep.regulated{1};
    idx = tv >= opts.tf-2;
    A = max(abs(zz(:,idx)),[],2);   e = max(abs(zz(1,idx)-zz(2,idx)));
    fprintf('SIM78 observer loop: amplitudes of [z; zhat] over t in [%g,%g]: %s; of z - zhat: %.6g\n',opts.tf-2,opts.tf,mat2str(A',6),e);
catch ME
    fprintf('SIM78 observer loop: ERROR %s\n',ME.message);
    for k = 1:numel(ME.stack),  fprintf('   at %s line %d\n',ME.stack(k).name,ME.stack(k).line);  end
end
diary off
