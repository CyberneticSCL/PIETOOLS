% SOL_ND: one case of T56_EXEC on Sol (12/04/2026): the label from ND_LABEL,
% MOSEK 11 on the path, the nd56 layout under scratch.
label = getenv('ND_LABEL');
addpath('/scratch/mpeet/pietools/solvers/mosek/11.0/toolbox/r2019b');
fprintf('sol_nd: label %s, mosekopt %s, %d threads\n',label,which('mosekopt'),maxNumCompThreads);
cd('/scratch/mpeet/pietools/nd56/tools');
t56_exec(label);
