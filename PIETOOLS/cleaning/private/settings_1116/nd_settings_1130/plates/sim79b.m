% sim79b: the closed loop of sim79 from the saved K, with the error stack.
root = 'C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS';
here = fileparts(mfilename('fullpath'));
cd(root); pietools_path_update;
diary(fullfile(here,'sim79b_diary.log'));
[PDE_t,stg] = PIETOOLS_PDE_Ex_2D_Plate_Eq_with_Controlled_Input(0,{});
PDE = initialize_PIETOOLS_PDE(PDE_t,true);   PIE = convert_PIETOOLS_PDE(PDE);
S = load(fullfile(here,'sim79_K.mat'));   K = S.K;
fprintf('K class %s, size %s\n',class(K),mat2str(size(K)));
PIEcl = closedLoopPIE(PIE,K);
disp('PIE.x_tab:'); disp(PIE.x_tab); disp('PIEcl.x_tab:'); disp(PIEcl.x_tab);
if strcmp(getenv('XTAB'),'1'),  PIEcl.x_tab = PIE.x_tab;  disp('x_tab of PIEcl set from PIE');  end
fprintf('PIEcl dim %d; T %s, B1 %s, C1 %s, D11 %s\n',PIEcl.dim,mat2str(size(PIEcl.T)),mat2str(size(PIEcl.B1)),mat2str(size(PIEcl.C1)),mat2str(size(PIEcl.D11)));
syms st real
om0 = 19.739;
uinput.w = sin(om0*st);
opts.plot = 'no';   opts.N = 8;   opts.tf = 8;   opts.dt = 1e-3;
try
    [sol,~] = PIESIM(PIEcl,opts,uinput);
    tv = sol.timedep.dtime;   zz = sol.timedep.regulated;
    if iscell(zz),  fprintf('regulated: cell %s, first %s\n',mat2str(size(zz)),mat2str(size(zz{1})));  zz = zz{1};  end
    idx = tv >= opts.tf-2;
    A = max(abs(zz(:,idx)),[],2);
    fprintf('SIM79 closed loop: amplitudes of z over t in [%g,%g]: %s; sqrt(sum A^2) %.6g\n',opts.tf-2,opts.tf,mat2str(A',6),sqrt(sum(A.^2)));
catch ME
    fprintf('SIM79 closed loop: ERROR %s\n',ME.message);
    for k = 1:numel(ME.stack),  fprintf('   at %s line %d\n',ME.stack(k).name,ME.stack(k).line);  end
end
diary off
