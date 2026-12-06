function prob = Sedumi2Mosek(A,b,c,K)
% SEDUMI2MOSEK (scratch shadow 2, 12/03/2026): runs the conversion of
% SOSTOOLS400 (ndopvar HEAD, copied as s2m_real), reports its time, the
% memory of MATLAB before and after, and the size of prob; then stops
% before mosekopt. Locates the 600 GiB of Sol job 3100127.
m0 = memory;  t0 = tic;
prob = s2m_real(A,b,c,K);
t1 = toc(t0);  m1 = memory;  w = whos('prob');
fprintf('CONV: %.1f s; MATLAB memory %.2f -> %.2f GB (max possible array %.1f GB); prob %.2f GB; bara %d entries; a %d x %d\n', ...
    t1,m0.MemUsedMATLAB/2^30,m1.MemUsedMATLAB/2^30,m1.MaxPossibleArrayBytes/2^30,w.bytes/2^30,numel(prob.bara.subi),size(prob.a,1),size(prob.a,2));
error('pdj:stop','Stopped before mosekopt (shadow 2).');
end
