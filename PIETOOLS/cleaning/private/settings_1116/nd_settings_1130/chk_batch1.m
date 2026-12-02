% CHK_BATCH1: the 1-D share of the integration tests (12/01/2026): the 'P'
% identity, the toolbox 'Q' forms with the closed loops, the dispatcher,
% and test_executives(true) (about 5 min).
here = 'C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130';
cd(here);
try,  chk_pid('1d');  catch ME,  fprintf('PID ERR %s\n',getReport(ME,'basic','hyperlinks','off'));  diary off;  end
for lab = {'wav1_est_tree','wav1_est_h2+tree','wav1_ctl_tree','wav1_ctl_h2+wt+tree'}
    try,  chk_dq(lab{1});  catch ME,  fprintf('CHK %s ERR %s\n',lab{1},getReport(ME,'basic','hyperlinks','off'));  diary off;  end
end
try,  chk_auto;  catch ME,  fprintf('AUTO ERR %s\n',getReport(ME,'basic','hyperlinks','off'));  end
cd('C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/testing_codes/private/executives/tests');
t0 = tic;
try,  test_executives(true);  catch ME,  fprintf('SUITE ERR %s\n',getReport(ME,'basic','hyperlinks','off'));  end
fprintf('SUITE time %.1f s\n',toc(t0));
p = System.Diagnostics.Process.GetCurrentProcess();   p.Refresh();
fprintf('PEAK working set %.2f GB\n',double(p.PeakWorkingSet64)/2^30);
