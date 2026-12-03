function pdn_path(withShadow)
% PDN_PATH(WITHSHADOW) puts the export of ndopvar HEAD (b4924d60) through
% its pietools_path_update, the settings file of D. Jagt and the scratch
% tools on the path, and no other PIETOOLS copy; WITHSHADOW true puts
% shadow/ (Sedumi2Mosek that records the SDP sizes and stops) first.
% Asserts that each name below resolves once, in the expected folder.
% MMP, 12/03/2026.
if nargin<1,  withShadow = false;  end
here = fileparts(fileparts(mfilename('fullpath')));     % .../platedj
H = fullfile(here,'ndopvar','PIETOOLS');
p = strsplit(path,pathsep);
p = p(startsWith(lower(p),lower('C:\Users\mpeet\OneDrive\Documents\GitHub\PIETOOLS')));
if ~isempty(p),  rmpath(p{:});  end
run(fullfile(H,'pietools_path_update.m'));
addpath(fullfile(here,'dj'));
addpath(fullfile(here,'tools'));
if withShadow,  addpath(fullfile(here,'shadow'));  end
names = {'lpivar','poslpivar','lpi_eq','poslpivar_settings_2d','settings_2d','settings2possopvar', ...
    'lpiprogram','lpisolve','sossolve','sospsimplify','pde_var','opvar','dopvar','Sedumi2Mosek','isdouble', ...
    'settings_PIETOOLS_stripped_2D_PIE2PDE_PlateEq_Top'};
for i = 1:numel(names)
    w = which(names{i},'-all');
    w = w(~startsWith(w,'built-in') & ~contains(w,'is a built-in') & ~startsWith(lower(w),lower(matlabroot)));
    w = w(~contains(w,[filesep '@']) | endsWith(w,[filesep '@' names{i} filesep names{i} '.m']));   % class methods of other classes
    nok = 1 + (withShadow && strcmp(names{i},'Sedumi2Mosek'));
    if numel(w)~=nok || ~startsWith(lower(w{1}),lower(here)) || (nok==2 && ~contains(w{1},[filesep 'shadow' filesep]))
        error('pdn_path:path','%s resolves %d times: %s',names{i},numel(w),strjoin(w,' | '));
    end
    fprintf('## %-52s %s\n',names{i},strrep(w{1},[here filesep],''));
end
m = which('mosekopt');
fprintf('## mosekopt %s\n',m);
if isempty(m),  error('pdn_path:mosek','mosekopt is not on the path.');  end
end
