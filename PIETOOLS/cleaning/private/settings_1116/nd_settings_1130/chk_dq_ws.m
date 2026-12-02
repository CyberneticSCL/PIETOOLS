% CHK_DQ_WS: the workstation share of the gain check (12/01/2026): 1-D
% estimator and controller, 2-D estimator (about 5 min in all).
for lab = {'wav1_est','wav1_est_h2','wav1_ctl','wav1_ctl_h2+wt','wav2_est'}
    try,    chk_dq(lab{1});
    catch ME,   fprintf('CHK %s ERR %s\n',lab{1},ME.message);   diary off;
    end
end
