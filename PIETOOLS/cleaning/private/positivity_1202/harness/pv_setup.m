function pv_setup(H)
% PV_SETUP(H) puts the export H, and no other PIETOOLS copy, on the path,
% asserts that each name the harness calls resolves once, inside H, and
% silences the 2025-field warning (the families build operators with it).
% The saved path holds the main checkout (matlabroot/toolbox/local/
% pathdef.m), so its entries are removed first; restoredefaultpath is not
% used because it also drops MOSEK and SeDuMi. The harness folder is the
% current folder.
% MMP, 12/02/2026.
p = strsplit(path,pathsep);
p = p(startsWith(lower(p),lower('C:\Users\mpeet\OneDrive\Documents\GitHub\PIETOOLS')));
if ~isempty(p),  rmpath(p{:});  end
addpath(genpath(H));
names = {'PIETOOLS_positivity','lpi_ineq','pie_disc','pie2piesim','piess','eye_opvar','int2opvar', ...
         'opvar','dopvar','pde_var','exec_info','lpi_solve_loop','getsol_lpivar','lpisettings', ...
         'PIETOOLS_stability','exec_sop_settings'};
Hn = lower(strrep(H,'/','\'));
for i = 1:numel(names)
    w = which(names{i},'-all');
    w = w(~startsWith(w,'built-in') & ~contains(w,'is a built-in') & ~startsWith(lower(w),lower(matlabroot)));
    if numel(w)~=1 || ~startsWith(lower(w{1}),Hn)
        error('pv_setup:path','%s resolves %d times: %s',names{i},numel(w),strjoin(w,' | '));
    end
end
warning('off','opvar:opvarField');
fprintf('## pv_setup: %d names resolve once in %s; %s\n',numel(names),H,char(datetime('now')));
end
