function lc_run(tag,cf)
% LC_RUN(TAG): examples 15 and 41 (cases.csv) through the library path with
% the eta gate (LC_ETA), on the export of ndopvar HEAD b4924d60 in
% ../platedj/ndopvar and no other PIETOOLS copy; results res_<TAG>.csv,
% diary diary_<TAG>.log. MMP, 12/03/2026.
here = fileparts(mfilename('fullpath'));
H = fullfile(fileparts(here),'platedj','ndopvar','PIETOOLS');
diary(fullfile(here,['diary_' tag '.log']));
p = strsplit(path,pathsep);
p = p(startsWith(lower(p),lower('C:\Users\mpeet\OneDrive\Documents\GitHub\PIETOOLS')));
if ~isempty(p),  rmpath(p{:});  end
run(fullfile(H,'pietools_path_update.m'));
addpath(here);
for fn = {'PIETOOLS_auto_execute','PIETOOLS_stability','lpisettings', ...
          'PIETOOLS_PDE_Ex_Timoshenko_Beam_2','PIETOOLS_PDE_Ex_Heat_Eq_w_Delayed_Boundary_Input'}
    w = which(fn{1},'-all');
    if numel(w)~=1 || ~startsWith(lower(w{1}),lower(H))
        error('lc_run:path','%s resolves %d times: %s',fn{1},numel(w),strjoin(w,' | '));
    end
    fprintf('## %s %s\n',fn{1},strrep(w{1},[H filesep],''));
end
fprintf('## mosekopt %s\n',which('mosekopt'));
fprintf('--- lc_run %s (%s)\n',tag,char(datetime('now')));
of = fullfile(here,['res_' tag '.csv']);    if exist(of,'file'),  delete(of);  end
if nargin<2,  cf = 'cases.csv';  end
lc_eta(fullfile(here,cf),of);
diary off
end
