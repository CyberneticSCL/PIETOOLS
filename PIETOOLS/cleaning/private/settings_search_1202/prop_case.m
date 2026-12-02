function prop_case(id)
% PROP_CASE(ID) runs library case ID through the library path with the
% settings change proposed on 12/02/2026 (README.md), for both of its tests
% and its peak memory (libcheck_st.m; diary prop_<ID>_diary.log, rows in
% prop_<ID>.csv):
%   '77'  st.lpi.ineq.dD = 1 (the tier lift in place of 0);
%   '78'  st.lpi.pos.len_sos{2} = [1 1;1 1;0 0], st.lpi.var.deg{2} = [0 1 1].
% MMP, 12/02/2026.
here = fileparts(mfilename('fullpath'));
if ispc
    root = 'C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS';
else
    root = '/scratch/mpeet/pietools/srch1202/PIETOOLS';
    addpath('/scratch/mpeet/pietools/solvers/mosek/11.0/toolbox/r2019b');
end
if isempty(which('poslpivar')),  run(fullfile(root,'pietools_path_update.m'));  end
addpath(here);  cd(here);
diary(fullfile(here,['prop_' id '_diary.log']));
switch id
    case '77',  fn = 'PIETOOLS_PDE_Ex_2D_Plate_Eq_Hinged';                  mf = @mod77;
    case '78',  fn = 'PIETOOLS_PDE_Ex_2D_Plate_Eq_with_Observed_Output';    mf = @mod78;
end
cf = ['prop_' id '_cases.csv'];     of = ['prop_' id '.csv'];
fid = fopen(cf,'w');  fprintf(fid,'id,file,index\n%s,%s,\n',id,fn);  fclose(fid);
if exist(of,'file'),  delete(of);  end
libcheck_st(cf,of,mf);
diary off
end

function s = mod77(s)
s.lpi.ineq.dD = 1;
end

function s = mod78(s)
s.lpi.pos.len_sos{2} = [1 1;1 1;0 0];
s.lpi.var.deg{2} = [0 1 1];
end
