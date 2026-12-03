function s2m_compare()
% S2M_COMPARE: Sedumi2Mosek of origin/master (s2m_old) against that of
% ndopvar HEAD (s2m_new) on random SDP data in the SeDuMi format that
% sossolve passes (A = At', m x n, columns: K.f free, then each PSD block
% vectorized in full; A not symmetric within a block, as sossolve's is
% not in general), and on symmetric data. isequal on every field of prob.
% 12/03/2026.
here = fileparts(mfilename('fullpath'));
addpath(here);
addpath(fullfile(fileparts(here),'master','PIETOOLS','SOSTOOLS400','internal','sparsityandstructure'));   % mat
rng(1);
cases = {struct('f',3,'s',[4 2],'m',7), struct('f',0,'s',5,'m',12), struct('f',10,'s',[1 6 3],'m',40), ...
         struct('f',5,'s',[20 9],'m',300), struct('f',2,'s',[3 3],'m',0), struct('f',50,'s',[60 25],'m',2000)};
nok = 0;    ntot = 0;
for sym = [false true]
    for t = 1:numel(cases)
        c0 = cases{t};  K = struct('f',c0.f,'l',0,'s',c0.s);
        n = c0.f + sum(c0.s.^2);   m = c0.m;
        A = sprand(m,n,min(1,30/max(n,1)));
        if sym      % each block row symmetric
            ptr = c0.f;
            for j = 1:numel(c0.s)
                s = c0.s(j);    idx = ptr+(1:s^2);    B = A(:,idx);
                T = reshape(1:s^2,s,s)';    A(:,idx) = (B + B(:,T(:)))/2;     ptr = ptr + s^2;
            end
        end
        b = randn(m,1);     c = sprandn(n,1,0.3);
        po = s2m_old(A,b,c,K);  pn = s2m_new(A,b,c,K);
        same = isequal(po,pn);  ntot = ntot + 1;    nok = nok + same;
        fprintf('sym %d case %d (m %d, K.f %d, K.s [%s], nnz %d): isequal %d\n',sym,t,m,c0.f,num2str(c0.s),nnz(A),same);
        if ~same
            fn = fieldnames(po.bara);
            for k = 1:numel(fn),  fprintf('   bara.%s equal %d\n',fn{k},isequal(po.bara.(fn{k}),pn.bara.(fn{k})));  end
        end
    end
end
fprintf('S2M SUMMARY %d/%d isequal\n',nok,ntot);
end
