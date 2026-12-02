% SOL_LIB73: the library-path acceptance of example 73 (its file, convert,
% PIETOOLS_auto_execute with the shipped st) on Sol; writes libcheck_73.csv.
addpath('/scratch/mpeet/pietools/solvers/mosek/11.0/toolbox/r2019b');
addpath('/scratch/mpeet/pietools/solvers/SeDuMi_1_3');
run('/scratch/mpeet/pietools/nd1130/PIETOOLS/pietools_path_update.m');
addpath('/scratch/mpeet/pietools/nd1130/jobs');
cd('/scratch/mpeet/pietools/nd1130/jobs');
diary('libcheck_73_diary.log');
libcheck_sol('lib73_cases.csv','libcheck_73.csv');
diary off
