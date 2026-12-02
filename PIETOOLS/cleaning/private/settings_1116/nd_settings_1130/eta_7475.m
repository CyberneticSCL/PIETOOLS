function eta_7475
% ETA_7475: the eta audit of examples 74 and 75 (MMP, 12/02/2026). The
% residual audit of 12/01 (DECISIONS R49) left out these two certificates
% of 11/30. Each example runs through the library path of LIBCHECK_SOL with
% its shipped st; every pass of the flagged executive is printed from
% info.hist, and the last pass is held to the census gate: status optimal
% and eta <= 1e-7. Diary eta_7475_diary.log, rows ETA.
here = fileparts(mfilename('fullpath'));
if isempty(which('poslpivar'))
    run('C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/pietools_path_update.m');
end
diary(fullfile(here,'eta_7475_diary.log'));
cases = {'74','PIETOOLS_PDE_Ex_3D_Transport_Reaction_Eq','info_stability';
         '75','PIETOOLS_PDE_Ex_3D_Reaction_Diffusion_Disturbance','info_Hinf_gain'};
s = @(x) num2str(x,'%.3g');     % empty fields print as '' and do not shift the format
for k = 1:size(cases,1)
    cf = fullfile(here,['eta_' cases{k,1} '_cases.csv']);
    of = fullfile(here,['eta_' cases{k,1} '.csv']);
    fid = fopen(cf,'w');  fprintf(fid,'id,file,index\n%s,%s,\n',cases{k,1},cases{k,2});  fclose(fid);
    if exist(of,'file'),  delete(of);  end
    t0 = tic;   libcheck_sol(cf,of);    tk = toc(t0);
    info = evalin('base',cases{k,3});
    for h = info.hist
        fprintf('ETA %s pass dw %d: %s, divergent %s, numerr %s, relres %s, eta %s, obj %s, ndv %d, m %d, build %.1f s, solve %.1f s\n', ...
            cases{k,1},h.dw,h.status,s(h.divergent),s(h.numerr),s(h.relres),s(h.eta), ...
            num2str(h.obj,'%.8g'),h.ndv,h.m,h.t_build,h.t_solve);
    end
    h = info.hist(end);
    gate = strcmp(h.status,'optimal') && h.eta <= 1e-7;
    fprintf('ETA %s verdict: %s, eta %s, gate %s, case time %.1f s\n',cases{k,1},h.status,s(h.eta),mat2str(gate),tk);
end
diary off
end
