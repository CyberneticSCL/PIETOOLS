function hd_run_checkout(P, dims, matfile, headcopy)
% HD_RUN_CHECKOUT(P,DIMS,MATFILE,HEADCOPY) runs test_high_dim_pde(DIMS) of the checkout P (its
% PIETOOLS folder) with the checkout alone on the path, and saves the results struct to MATFILE.
% Before the run, compares the checkcode message ids of the test with those of HEADCOPY (the
% committed version, written outside the path).
restoredefaultpath;
old = cd(P);  evalc('pietools_path_update');  cd(old);
warning('off','MATLAB:mpath:privateDirectoriesNotAllowedOnPath');
warning('off','MATLAB:rmpath:DirNotFound');
% Drop agent worktrees and records from the path
pe = strsplit(path, pathsep);
drop = pe(contains(pe,[filesep '.claude']) | startsWith(pe,fullfile(P,'cleaning')) | ...
          startsWith(pe,fullfile(P,'orphaned_file')));
if ~isempty(drop), rmpath(strjoin(drop, pathsep)); end
% The classes resolve in the checkout, first, and nowhere else in the repository
for fn = {'opvar','polynomial','pde_struct','apply_sopvar'}
    w = which(fn{1},'-all');
    if isempty(w) || ~startsWith(lower(w{1}), lower(P)) || any(contains(w,[filesep '.claude']))
        error('hd_run:path','%s resolves to: %s', fn{1}, strjoin(w,' | '));
    end
end
testdir = fullfile(P,'testing_codes','private','converters','tests','high_dim');
cd(testdir);
fprintf('test file: %s\nopvar:     %s\nMATLAB %s, %s\n', which('test_high_dim_pde'), which('opvar'), ...
    version, char(datetime('now')));
% checkcode ids, committed versus fixed
ids = @(f) sort({checkcode(f,'-id').id});
a = ids(headcopy);  b = ids(fullfile(testdir,'test_high_dim_pde.m'));
fprintf('checkcode: committed %d messages, fixed %d, same ids: %d\n\n', numel(a), numel(b), isequal(a,b));
t = tic;
results = test_high_dim_pde(dims);
fprintf('total %.1f s\n', toc(t));
save(matfile, 'results');
end
