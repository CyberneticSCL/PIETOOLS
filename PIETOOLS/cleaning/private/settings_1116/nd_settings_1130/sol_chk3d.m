% SOL_CHK3D: one case of CHK_3D on Sol (12/01/2026): the label from
% ND_LABEL, the solvers and the nd1130 tree on the path.
label = getenv('ND_LABEL');
addpath('/scratch/mpeet/pietools/solvers/mosek/11.0/toolbox/r2019b');
addpath('/scratch/mpeet/pietools/solvers/SeDuMi_1_3');
run('/scratch/mpeet/pietools/nd1130/PIETOOLS/pietools_path_update.m');
addpath('/scratch/mpeet/pietools/nd1130/jobs');
fprintf('sol_chk3d: label %s, mosekopt %s\n',label,which('mosekopt'));
chk_3d(label);
