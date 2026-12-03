function lf_checkcode(P, headdir)
% LF_CHECKCODE(P,HEADDIR) prints the checkcode messages of pie_witness.m and
% PIESIM_initial_setup.m in the tree P and in HEADDIR (HEAD copies, same file names)
F = {fullfile(P,'executives','utility_functions','pie_witness.m'), ...
     fullfile(P,'PIESIM','PIESIM_routines','PIESIM_Setup','PIESIM_initial_setup.m')};
for k = 1:numel(F)
    [~,nm,ext] = fileparts(F{k});
    for src = {headdir, ''}
        if isempty(src{1}),  f = F{k};  lab = 'tree';  else,  f = fullfile(src{1},[nm ext]);  lab = 'HEAD';  end
        m = checkcode(f,'-id');
        fprintf('%s %s: %d messages\n', lab, [nm ext], numel(m));
        for j = 1:numel(m),  fprintf('    %4d %-10s %s\n', m(j).line, m(j).id, m(j).message);  end
    end
end
end
