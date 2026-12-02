% CHK_POSTFF: tests of the working tree after the fast-forward to
% origin/ndopvar dc39e17d (12/01/2026, before the commit): the full
% test_executives, the 1-D 'Q' closed loops, the dispatcher, example 80.
here = 'C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130';
cd('C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/testing_codes/private/executives/tests');
t0 = tic;
try,  test_executives(false);  catch ME,  fprintf('SUITE ERR %s\n',getReport(ME,'basic','hyperlinks','off'));  end
fprintf('SUITE time %.1f s\n',toc(t0));
cd(here);
for lab = {'wav1_est_tree','wav1_ctl_tree'}
    try,  chk_dq(lab{1});  catch ME,  fprintf('CHK %s ERR %s\n',lab{1},getReport(ME,'basic','hyperlinks','off'));  diary off;  end
end
try,  chk_auto;  catch ME,  fprintf('AUTO ERR %s\n',getReport(ME,'basic','hyperlinks','off'));  end
try
    clear stateNameGenerator
    [PDE80,st80] = PIETOOLS_PDE_Ex_2D_Wave_Eq_Disturbance(0,{});    PIE80 = convert_PIETOOLS_PDE(PDE80);
    st80.sop.verbose = false;   t0 = tic;
    [~,~,i1] = PIETOOLS_stability(PIE80,st80,'Q');
    [~,~,g80,i2] = PIETOOLS_Hinf_gain(PIE80,st80,'Q');
    fprintf('EX80 stability Q %s (eta %.2g); gain Q %s %.8g (eta %.2g), modal 0.0937489; %.1f s\n',i1.status,i1.hist(end).eta,i2.status,g80,i2.hist(end).eta,toc(t0));
catch ME,  fprintf('EX80 ERR %s\n',getReport(ME,'basic','hyperlinks','off'));
end
p = System.Diagnostics.Process.GetCurrentProcess();   p.Refresh();
fprintf('PEAK working set %.2f GB\n',double(p.PeakWorkingSet64)/2^30);
