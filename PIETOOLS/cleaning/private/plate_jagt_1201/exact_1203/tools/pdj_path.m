function pdj_path(withShadow,tree)
% PDJ_PATH(WITHSHADOW,TREE) puts the export TREE ('master', the default:
% origin/master 998a68cc; 'v50': the tag v5.0 79176b29), the files of
% D. Jagt and the scratch tools on the path, and no other PIETOOLS copy.
% WITHSHADOW true puts the folder shadow/ (a Sedumi2Mosek that records the
% SDP sizes and stops) first. Asserts that each name below resolves
% exactly once, in the expected folder. MMP, 12/03/2026.
% 12/03 16:10: TREE added; the three files D. Jagt sent on 12/03
% (lpivar_2d_new, lpi_ineq_2d_alt, degbalance_alt) are checked too.
if nargin<1,  withShadow = false;  end
if nargin<2,  tree = 'master';  end
here = fileparts(fileparts(mfilename('fullpath')));     % .../platedj
H = fullfile(here,tree,'PIETOOLS');
p = strsplit(path,pathsep);
p = p(startsWith(lower(p),lower('C:\Users\mpeet\OneDrive\Documents\GitHub\PIETOOLS')));
if ~isempty(p),  rmpath(p{:});  end
addpath(genpath(H));
addpath(fullfile(here,'dj'));
addpath(fullfile(here,'tools'));
if withShadow,  addpath(fullfile(here,'shadow'));  end
names = {'lpivar_2d','poslpivar_2d','lpi_eq_2d','get_eq_opts_2D','lpiprogram','lpisolve', ...
    'sossolve','pde_var','opvar2d','dopvar2d','dpvar','Sedumi2Mosek', ...
    'settings_PIETOOLS_stripped_2D_PIE2PDE_PlateEq_Top','PIETOOLS_PIE2PDE_stability_2D_Top','PlateEq_PIE2PDE', ...
    'lpivar_2d_new','lpi_ineq_2d_alt','degbalance_alt'};
for i = 1:numel(names)
    w = which(names{i},'-all');
    w = w(~startsWith(w,'built-in') & ~contains(w,'is a built-in') & ~startsWith(lower(w),lower(matlabroot)));
    w = w(~contains(w,[filesep '@']) | endsWith(w,[filesep '@' names{i} filesep names{i} '.m']));   % class methods of other classes
    nok = 1 + (withShadow && strcmp(names{i},'Sedumi2Mosek'));         % the shadow first, then the export
    if numel(w)~=nok || ~startsWith(lower(w{1}),lower(here)) || (nok==2 && ~contains(w{1},[filesep 'shadow' filesep]))
        error('pdj_path:path','%s resolves %d times: %s',names{i},numel(w),strjoin(w,' | '));
    end
    fprintf('## %-52s %s\n',names{i},strrep(w{1},[here filesep],''));
end
m = which('mosekopt');
fprintf('## mosekopt %s\n',m);
if isempty(m),  error('pdj_path:mosek','mosekopt is not on the path.');  end
end
