% SOL_STUDY: one case of the 3-D matrix on Sol: the label from ND_LABEL,
% the solvers and the nd1130 tree on the path, then STUDY3D.
label = getenv('ND_LABEL');
addpath('/scratch/mpeet/pietools/solvers/mosek/11.0/toolbox/r2019b');
addpath('/scratch/mpeet/pietools/solvers/SeDuMi_1_3');
run('/scratch/mpeet/pietools/nd1130/PIETOOLS/pietools_path_update.m');
addpath('/scratch/mpeet/pietools/nd1130/jobs');
fprintf('sol_study: label %s, mosekopt %s, host %s\n',label,which('mosekopt'),getenv('HOSTNAME'));
study3d(label);
