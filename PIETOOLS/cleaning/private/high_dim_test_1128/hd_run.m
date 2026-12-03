function hd_run(P, testdir, matfile)
% HD_RUN(P,TESTDIR,MATFILE) runs test_high_dim_pde (default: the 18 systems
% in 4 spatial variables) from the folder TESTDIR, with the export P alone
% on the path, and saves the results struct to MATFILE.
restoredefaultpath;
old = cd(P);  evalc('pietools_path_update');  cd(old);
warning('off','MATLAB:mpath:privateDirectoriesNotAllowedOnPath');
% No entry of the checkout on the path; the classes resolve in the export
REPO = 'C:\Users\mpeet\OneDrive\Documents\GitHub\PIETOOLS';
pe = strsplit(path, pathsep);
bad = pe(startsWith(lower(pe), lower(REPO)));
if ~isempty(bad), error('hd_run:path','checkout on the path: %s', strjoin(bad,'; ')); end
for fn = {'opvar','polynomial','pde_struct','apply_sopvar','pietools_path_update'}
    w = which(fn{1});
    if isempty(w) || ~startsWith(lower(w), lower(P))
        error('hd_run:path','%s resolves to "%s"', fn{1}, w);
    end
end
cd(testdir);
fprintf('test file:        %s\n', which('test_high_dim_pde'));
fprintf('high_dim_systems: %s\n', which('high_dim_systems'));
fprintf('opvar:            %s\n', which('opvar'));
fprintf('MATLAB %s, %s\n\n', version, char(datetime('now')));
t = tic;
results = test_high_dim_pde;
fprintf('total %.1f s\n', toc(t));
save(matfile, 'results');
end
