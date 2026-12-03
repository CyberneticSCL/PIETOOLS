function cr_batch(listname)
% CR_BATCH(LISTNAME) runs the runs of CR_LISTS(LISTNAME) in this MATLAB
% process, one CR_RUN each, in order; a failing run is recorded and the
% next one starts.
here = fileparts(mfilename('fullpath'));
ROOT = fileparts(fileparts(fileparts(here)));       % .../PIETOOLS
addpath(fullfile(ROOT,'PIETOOLS_demos','cuadmm'));
cuadmm_path('reset');                                % PIETOOLS + solvers only
addpath(here);
L = cr_lists(listname);
fprintf('CRBATCH %s: %d runs\n',listname,size(L,1));
for k = 1:size(L,1)
    cr_run(L{k,:});
end
fprintf('CRDONE %s\n',listname);
end
