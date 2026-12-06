function pdj_ineq_symdemo(label,mode)
% PDJ_INEQ_SYMDEMO(LABEL,MODE): the executive of D. Jagt
% (PIETOOLS_PIE2PDE_stability_2D_Top) with its settings file in mode MODE
% ('lpi_ineq' or 'lpi_eq'), on the 2-D heat equation x_t = x_s1s1 + x_s2s2,
% Dirichlet on [0,1]^2: a program small enough to solve here. Saves the
% solved Q and T to logs/<LABEL>_info.mat and runs pdj_symcheck: is T'Q
% self-adjoint at the solution? MMP, 12/03/2026.
% LABEL tokens (joined by '_'): 'eq' selects MODE 'lpi_eq' (default
% 'lpi_ineq'); 'q1' sets LF_deg as the settings file builds it (its lines
% 107-131) from degs_1d = [0,1,1,2] in place of dval*[0,3,3,6]: Q of
% degree 1, so that the slacks of degbalance_alt fit this workstation.
v = strsplit(label,'_');
if nargin<2,  mode = 'lpi_ineq';  if any(strcmp(v,'eq')),  mode = 'lpi_eq';  end,  end
here = fileparts(fileparts(mfilename('fullpath')));
diary(fullfile(here,'logs',[label '_diary.log']));
pdj_path(false,'master');
pvar s1 s2 t
clear stateNameGenerator
dom = [0,1;0,1];
% 'lam<k>': x_t = x_s1s1 + x_s2s2 + k x, unstable for k > 2 pi^2 = 19.74
lam = 0;    for k = 1:numel(v),  if startsWith(v{k},'lam'),  lam = str2double(v{k}(4:end));  end,  end
x = pde_var(1,[s1;s2],dom,[2;2]);
PDE = [diff(x,t)==diff(x,s1,2)+diff(x,s2,2)+lam*x;
       subs(x,s1,0)==0;  subs(x,s1,1)==0;  subs(x,s2,0)==0;  subs(x,s2,1)==0];
PDE = initialize(PDE);  PIE = convert(PDE);
settings = settings_PIETOOLS_stripped_2D_PIE2PDE_PlateEq_Top(1,mode);
settings.eppos = 1e-4*ones(4,1);    settings.epneg = 0;
settings.sos_opts.solver = 'mosek';  settings.sos_opts.simplify = true;
if any(strcmp(v,'q1'))
    degs_1d = [0,1,1,2];    degs = degs_1d+degs_1d';
    settings.LF_deg.dx = {degs(2,1); degs(2:4,1); degs(2:4,1)};
    settings.LF_deg.dy = {degs(1,2), degs(1,2:4), degs(1,2:4)};
    settings.LF_deg.d2 = {degs(1:2,1:2), degs(1:2,1:4), degs(1:2,1:4);
                          degs(1:4,1:2), degs, degs;
                          degs(1:4,1:2), degs, degs};
end
fprintf('SYMDEMO %s: mode %s, LF_use_ineq %d, use_lpi_ineq %d\n',label,mode,settings.LF_use_ineq,settings.use_lpi_ineq);
t0 = tic;
[prog,Qop,~,solve_val] = PIETOOLS_PIE2PDE_stability_2D_Top(PIE,settings);
in = prog.solinfo.info;
fprintf('SYMDEMO %s: %.1f s, %d dvars, solve_val %g, feasratio %.4f, pinf %d, dinf %d, numerr %d\n', ...
    label,toc(t0),numel(prog.decvartable),solve_val,in.feasratio,in.pinf,in.dinf,in.numerr);
Qsol = getsol_lpivar_2d(prog,Qop);     Tsol = PIE.T;
save(fullfile(here,'logs',[label '_info.mat']),'in','solve_val','Qsol','Tsol');
pdj_symcheck(label);
diary off
end
