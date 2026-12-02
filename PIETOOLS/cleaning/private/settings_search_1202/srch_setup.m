% SRCH_SETUP: the catalog rows of library cases 73-80 for ex_search, built in
% the srch1202 tree on Sol (MMP, 12/02/2026; README.md). lb_setup resets the
% path, so MOSEK (whose path heatNd_path names for Windows only) is added after.
H = '/scratch/mpeet/pietools/srch1202/PIETOOLS/testing_codes/private/baselines/2026-11-18_studies/private';
cd(H);  lb_setup();
addpath('/scratch/mpeet/pietools/solvers/mosek/11.0/toolbox/r2019b');
C = lb_catalog_add({'73','74','75','76','77','78','79','80'});
for j = find(startsWith({C.key},{'PDE:73','PDE:74','PDE:75','PDE:76','PDE:77','PDE:78','PDE:79','PDE:80'}))
    fprintf('CAT %s: %s, dim %s\n',C(j).key,C(j).exec,num2str(C(j).dim));
end
