function prob = Sedumi2Mosek(A,b,c,K)
% SEDUMI2MOSEK (scratch shadow 3, 12/04/2026): the conversion of SOSTOOLS400
% (ndopvar HEAD, copied as s2m_real), then writes the MOSEK task file
% task/plate_asis.task for the MOSEK command-line tool, and stops before
% mosekopt. The tool then prints MOSEK's own presolve and factor log.
prob = s2m_real(A,b,c,K);
f = fullfile(fileparts(fileparts(mfilename('fullpath'))),'task','plate_asis.task');
t0 = tic;  [r,res] = mosekopt(sprintf('write(%s) echo(0)',f),prob);  %#ok<ASGLU>
d = dir(f);
fprintf('TASK: %s written in %.1f s, %.2f GB (mosekopt rcode %d)\n',f,toc(t0),d.bytes/2^30,r);
error('pdj:stop','Stopped after writing the task file (shadow 3).');
end
