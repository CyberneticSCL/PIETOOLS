function ds_etarows(H)
% DS_ETAROWS(H) why eta passes residuals that relres does not: for 1-D
% cases in versions a and c, the rows of the SDP equality system A x = b
% at the returned point, rebuilt as SOSSOLVE forms them (At = RR'*Atf with
% RR a block permutation, so the row norms of A are the column norms of
% Atf = [prog.expr.At{:}]; b = [prog.expr.b{:}]; r = Atf'*RRx - b):
% ||b||, the row norms ||A_i|| (median, max), max|x|, and the row of
% largest |r_i| with its ||A_i||, |b_i| and its term of eta,
% |r_i|/(||A_i|| max|x| + |b_i|). Checks the rebuilt relres and eta
% against those of the solver report.
% MMP, 12/03/2026.
ds_setup(H);
l1 = pi^2;
cs = {'stab','D',[10 11],0.9*l1,'a'; 'stab','D',[10 11],0.9*l1,'c'; 'stab','D',[2 3],1.5*l1,'a'; ...
      'hinf','G',[10 11],0,'a'; 'hinf','G',[10 11],0,'c'};
for i = 1:size(cs,1)
    [exe,kind,dom,lam,ver] = cs{i,:};
    sk = kind;  if strcmp(exe,'hinf'),   sk = 'G';   end
    PIE = ds_sys(sk,dom,lam,'a');   if strcmp(ver,'c'),     PIE = ds_unitpie(PIE);  end
    if strcmp(exe,'stab'),  [prog,~,info] = PIETOOLS_stability(PIE,[],'P');
    else,                   [prog,~,~,info] = PIETOOLS_Hinf_gain(PIE,[],'Q');
    end
    Atf = [prog.expr.At{:}];    b = full(vertcat(prog.expr.b{:}));
    x = full(prog.solinfo.RRx);     xm = max(abs(x));
    r = full(Atf'*x - b);       rn = full(sqrt(sum(Atf.^2,1)))';    bb = abs(b);
    on = rn>1e-12*max(rn) | bb>1e-12*max(bb);
    e = abs(r)./(rn*xm + bb + realmin);     e(~on) = 0;
    [~,k] = max(abs(r));
    fprintf(['  %s %s [%g,%g] lam/lam* %.2g ver %s: %s; rebuilt relres %.2e (solver %.2e), eta %.2e (solver %.2e); ' ...
             '||b|| %.2e, max|x| %.2e, ||A_i|| median %.2e max %.2e; row of largest |r_i|: |r_i| %.2e, ||A_i|| %.2e, ' ...
             '|b_i| %.2e, eta term %.2e\n'], ...
            exe,kind,dom,lam/(pi^2/diff(dom)^2),ver,info.status,norm(r)/norm(b),info.hist(end).relres, ...
            max(e),info.hist(end).eta,norm(b),xm,median(rn(on)),max(rn),abs(r(k)),rn(k),bb(k),e(k));
end
fprintf('## ds_etarows done %s, peak %.2f GB\n',char(datetime('now')),ds_peak());
end
