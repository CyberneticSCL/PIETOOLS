% AV_SOL: one variant of the autonomous run of 12/03/2026 on Sol (tag from AV_TAG).
addpath('/scratch/mpeet/pietools/solvers/mosek/11.0/toolbox/r2019b');
fprintf('av_sol: tag %s, mosekopt %s, %d threads\n',getenv('AV_TAG'),which('mosekopt'),maxNumCompThreads);
cd('/scratch/mpeet/pietools/auto1203');
av_one(getenv('AV_TAG'));
