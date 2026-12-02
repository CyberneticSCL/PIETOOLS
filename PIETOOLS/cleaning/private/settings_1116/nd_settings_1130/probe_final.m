function probe_final(label)
% PROBE_FINAL(LABEL) the acceptance run of 11/30 on the workstation after
% the edits: (i) test_executives(false), the 1-D and 2-D checks and the new
% 3-D checks (e); (ii) libcheck on the 3-D library examples 53, 54, 55,
% 73, 74, 75 with their shipped settings (lib3d_cases.csv, hopeless cases
% last), rows in libcheck_3d.csv. Diary LABEL_diary.log.
here = fileparts(mfilename('fullpath'));
diary(fullfile(here,[label '_diary.log']));
root = 'C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS';
if isempty(which('poslpivar')),  run(fullfile(root,'pietools_path_update.m'));  end
warning('off','sopvar:noncanonicalMultiplier');
warning('off','sdopvar:noncanonicalMultiplier');
fprintf('--- %s (%s)\n',label,datestr(now,'yyyy-mm-dd HH:MM:SS'));
t0 = tic;
try
    cd(fullfile(root,'testing_codes','private','executives','tests'));
    test_executives(false);
    fprintf('(i) test_executives(false) passed, %.1f s (%s)\n',toc(t0),datestr(now,'HH:MM:SS'));
catch ME
    fprintf('(i) test_executives(false) ERR %.1f s: %s\n%s\n',toc(t0),ME.message,getReport(ME,'basic','hyperlinks','off'));
end
cd(here);
addpath(fullfile(root,'testing_codes','private','baselines','2026-11-18_studies','private'));
t0 = tic;
try
    libcheck(fullfile(here,'lib3d_cases.csv'),fullfile(here,'libcheck_3d.csv'));
    fprintf('(ii) libcheck done, %.1f s (%s)\n',toc(t0),datestr(now,'HH:MM:SS'));
catch ME
    fprintf('(ii) libcheck ERR %.1f s: %s\n%s\n',toc(t0),ME.message,getReport(ME,'basic','hyperlinks','off'));
end
fprintf('--- done (%s)\n',datestr(now,'yyyy-mm-dd HH:MM:SS'));
diary off
end
