function legacy_setup(H,names)
% LEGACY_SETUP(H,NAMES) puts the export H, and no other PIETOOLS copy, on
% the path, and asserts that each of NAMES resolves exactly once, inside H.
% The saved path holds the main checkout (matlabroot/toolbox/local/
% pathdef.m), so its entries are removed first; restoredefaultpath is not
% used because it also drops MOSEK and SeDuMi.
% MMP, 11/29/2026.
p = strsplit(path,pathsep);
p = p(startsWith(lower(p),lower('C:\Users\mpeet\OneDrive\Documents\GitHub\PIETOOLS')));
if ~isempty(p),  rmpath(p{:});  end
addpath(genpath(H));
Hn = lower(strrep(H,'/','\'));
for i = 1:numel(names)
    w = which(names{i},'-all');
    w = w(~startsWith(w,'built-in') & ~contains(w,'is a built-in') & ~startsWith(lower(w),lower(matlabroot)));
    if numel(w)~=1 || ~startsWith(lower(w{1}),Hn)
        error('legacy_setup:path','%s resolves %d times outside MATLAB: %s',names{i},numel(w),strjoin(w,' | '));
    end
end
fprintf('## path: %d names resolve once, in %s\n',numel(names),H);
end
