function sd_setup_path(P, hide_sym)
% SD_SETUP_PATH(P,HIDE_SYM) puts the PIETOOLS tree P alone on the saved path: every entry under the
% checkout is removed, P is added by its own pietools_path_update (run from P), entries under
% P/cleaning, P/orphaned_file and any .claude folder are dropped, and pietools_path_update must
% resolve once, inside P. HIDE_SYM true also removes every entry under matlabroot/toolbox/symbolic
% and asserts that syms, sym, matlabFunction no longer resolve.
% Called from a local function (not one with a nested function): pietools_path_update is a script.
warning('off','MATLAB:rmpath:DirNotFound');
P = strrep(P, '/', filesep);
repo ='C:\Users\mpeet\OneDrive\Documents\GitHub\PIETOOLS';
pe = strsplit(path, pathsep);
rm = pe(startsWith(lower(pe), lower(repo)));
if ~isempty(rm), rmpath(strjoin(rm, pathsep)); end
old = cd(P);  evalc('pietools_path_update');  cd(old);
pe = strsplit(path, pathsep);
drop = pe(contains(pe,[filesep '.claude']) | startsWith(pe,fullfile(P,'cleaning')) | ...
          startsWith(pe,fullfile(P,'orphaned_file')));
if ~isempty(drop), rmpath(strjoin(drop, pathsep)); end
w = which('pietools_path_update','-all');
assert(numel(w)==1 && startsWith(lower(w{1}),lower(P)), 'path: %s', strjoin(w,' | '));
w = which('PIESIM','-all');
assert(numel(w)==1 && startsWith(lower(w{1}),lower(P)), 'PIESIM: %s', strjoin(w,' | '));
if nargin>1 && hide_sym
    sb = lower(fullfile(matlabroot,'toolbox','symbolic'));
    pe = strsplit(path, pathsep);
    h = pe(startsWith(lower(pe), sb));
    rmpath(strjoin(h, pathsep));
    assert(~exist('syms','file') && ~exist('sym','class') && ~exist('matlabFunction','file'), ...
        'Symbolic Math Toolbox still resolves');
    fprintf('sd_setup_path: %s, %d Symbolic Math Toolbox entries removed\n', P, numel(h));
else
    fprintf('sd_setup_path: %s, full path\n', P);
end
end
