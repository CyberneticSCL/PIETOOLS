function R = h2h_tau(prog,ftau)
% R = H2H_TAU(PROG,FTAU) scores cuADMM's solution X_opt.txt of the
% head-to-head program PROG (H2H_EVAL) and writes twice its trace (PSD
% block traces plus the sum of |free variables|, the trace of the
% minimal split x = x+ - x-) to FTAU, the trace bound for cuHALLaR.
din = fullfile(tempdir,['cr_h2h_' prog]);
x = load(fullfile(din,'X_opt.txt'));
R = h2h_eval(din,x);
fid = fopen(ftau,'w');  fprintf(fid,'%.6g\n',2*R.trace);  fclose(fid);
fprintf('H2H TAU %s: cuADMM relres %.3g, worst min eig / max eig %.3g, trace %.6g, bound %.6g\n', ...
    prog,R.relres,R.mineig_rel,R.trace,2*R.trace);
end
