% MEM_LIB: one library case through the library path (libcheck_sol: the
% example file, its st, convert, PIETOOLS_auto_execute) in the srch1202
% tree on Sol, for the peak memory of its tests at the shipped settings
% (Slurm MaxRSS of the job). MMP, 12/02/2026 (maintainer: "add a short
% required memory comment to every 2D/3D example").
id = getenv('MEM_ID');  fn = getenv('MEM_FN');
addpath('/scratch/mpeet/pietools/solvers/mosek/11.0/toolbox/r2019b');
run('/scratch/mpeet/pietools/srch1202/PIETOOLS/pietools_path_update.m');
addpath('/scratch/mpeet/pietools/srch1202/mem1202');
cd('/scratch/mpeet/pietools/srch1202/mem1202');
cf = ['case_' id '.csv'];   fid = fopen(cf,'w');  fprintf(fid,'id,file,index\n%s,%s,\n',id,fn);  fclose(fid);
of = ['mem_' id '.csv'];    if exist(of,'file'),  delete(of);  end
libcheck_sol(cf,of);
