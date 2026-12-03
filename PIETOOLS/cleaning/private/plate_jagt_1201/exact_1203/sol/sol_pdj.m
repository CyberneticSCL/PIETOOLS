% SOL_PDJ: one case of PDJ_RUN on Sol (12/03/2026): the label from
% PDJ_LABEL, MOSEK 11 on the path, the platedj layout under scratch.
label = getenv('PDJ_LABEL');
addpath('/scratch/mpeet/pietools/solvers/mosek/11.0/toolbox/r2019b');
fprintf('sol_pdj: label %s, mosekopt %s, %d threads\n',label,which('mosekopt'),maxNumCompThreads);
cd('/scratch/mpeet/pietools/platedj/tools');
pdj_run(label);
