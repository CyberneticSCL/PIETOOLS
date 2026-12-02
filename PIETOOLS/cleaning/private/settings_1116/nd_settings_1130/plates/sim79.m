% sim79: closed-loop check of example 79 (12/01/2026). The gain K of
% PIETOOLS_Hinf_control on the example PIE (its st), the closed loop by
% closedLoopPIE, and PIESIM of the open and the closed loop under
% w(t) = sin(om0*t), om0 = 19.739 (the open-loop resonance), zero initial
% state; the steady amplitudes of z over t in [tf-2, tf] estimate |T(i om0)|
% (open loop: modal 0.0134900; closed loop: certified <= 0.0099719).
root = 'C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS';
here = fileparts(mfilename('fullpath'));
cd(root); pietools_path_update;
diary(fullfile(here,'sim79_diary.log'));
[PDE_t,stg] = PIETOOLS_PDE_Ex_2D_Plate_Eq_with_Controlled_Input(0,{});
PDE = initialize_PIETOOLS_PDE(PDE_t,true);   PIE = convert_PIETOOLS_PDE(PDE);
t0 = tic;   [prog,K,gam,~,~,info] = PIETOOLS_Hinf_control(PIE,stg);
fprintf('SIM79 synthesis: %s, gam %.8g, %.1f s\n',info.status,gam,toc(t0));
PIEcl = closedLoopPIE(PIE,K);
save(fullfile(here,'sim79_K.mat'),'K','gam');
syms st real          % PIESIM reads the time variable st
om0 = 19.739;
uinput.w = sin(om0*st);
opts.plot = 'no';   opts.N = 8;   opts.tf = 8;   opts.dt = 1e-3;
for c = {'open','closed'}
    try
        t1 = tic;
        if strcmp(c{1},'open')
            uo = uinput;  uo.u = 0*st;         % u = 0
            [sol,~] = PIESIM(PIE,opts,uo);
        else
            [sol,~] = PIESIM(PIEcl,opts,uinput);
        end
        tv = sol.timedep.dtime;   zz = sol.timedep.regulated{1};
        idx = tv >= opts.tf-2;
        A = max(abs(zz(:,idx)),[],2);
        fprintf('SIM79 %s loop: amplitudes of z over t in [%g,%g]: %s; sqrt(sum A^2) %.6g; %.1f s\n', ...
            c{1},opts.tf-2,opts.tf,mat2str(A',6),sqrt(sum(A.^2)),toc(t1));
    catch ME
        fprintf('SIM79 %s loop: ERROR %s\n',c{1},strrep(ME.message,newline,' '));
    end
end
diary off
