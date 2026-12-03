function R = h2h_import(solver,prog,dout)
% R = H2H_IMPORT(SOLVER,PROG,DOUT) reads the solution SOLVER wrote for the
% head-to-head program PROG (files copied to the folder DOUT) and scores
% it with H2H_EVAL against cuADMM's input files of PROG.
%   'culorads': DOUT/<PROG>.out.mat, fields primal_sdp (cell, the n_c x r_c
%               factor R of each PSD block, X = R*R'; 14:50 11/30: full
%               blocks were assumed, wrong on the h2h programs) and
%               primal_lp (the 2k split free variables, values: the DIMACS
%               residual cuLoRADS prints is reproduced with them);
%   'cardal'  : DOUT/<PROG>_primal_factor.txt (each cone's n_c x r_c factor,
%               column-major, cones in order), <PROG>_rank_list.txt, and an
%               LP vector file *lp* when present;
%   'cuhallar': DOUT/cuhallar_<PROG>.out.primal.txt, the factor Y of the
%               one merged block (H2H_CU2SDPA1), X = Y*Y'.
din = fullfile(tempdir,['cr_h2h_' prog]);
fid = fopen(fullfile(din,'blk.txt'));  B = textscan(fid,'%s %d');  fclose(fid);
types = [B{1}{:}];  sz = double(B{2});  ns = sz(types=='s');  k = sum(sz(types=='u'));
X = cell(1,numel(ns));  xlp = [];  rk = NaN;
switch solver
    case 'culorads'
        S = load(fullfile(dout,[prog '.out.mat']));
        rk = cellfun(@(R) size(R,2),S.primal_sdp(:)');  xlp = S.primal_lp(:);
        X = cellfun(@(R) R*R',S.primal_sdp(:)','UniformOutput',false);   % 11/30 14:50: factors
    case 'cardal'
        v = load(fullfile(dout,[prog '_primal_factor.txt']));
        rk = load(fullfile(dout,[prog '_rank_list.txt']));  o = 0;
        for c = 1:numel(ns)
            V = reshape(v(o+1:o+ns(c)*rk(c)),ns(c),rk(c));  o = o + ns(c)*rk(c);  X{c} = V*V';
        end
        f = dir(fullfile(dout,'*lp*'));  if ~isempty(f), xlp = load(fullfile(dout,f(1).name)); end
    case 'cuhallar'
        Y = readmatrix(fullfile(dout,['cuhallar_' prog '.out.primal.txt']));
        Y = Y(:,all(isfinite(Y),1));  rk = size(Y,2);  g = 0;
        for c = 1:numel(ns), Yc = Y(g+1:g+ns(c),:);  X{c} = Yc*Yc';  g = g + ns(c);  end
        Yl = Y(g+1:g+2*k,:);  xlp = sum(Yl.^2,2);                % diagonal of the LP part of Y*Y'
end
if isempty(xlp), xlp = zeros(2*k,1); end
xf = xlp(1:k) - xlp(k+1:2*k);
R = h2h_eval(din,struct('X',{X},'xf',xf));
R.rank = rk;
fprintf('H2H SCORE %s %s: relres %.3g, worst min eig / max eig %.3g, ranks %s\n', ...
    solver,prog,R.relres,R.mineig_rel,mat2str(rk));
end
