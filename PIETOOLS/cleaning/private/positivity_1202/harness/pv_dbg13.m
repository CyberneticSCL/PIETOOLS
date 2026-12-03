function pv_dbg13(H)
% Debug: the kernels of a 2-D 'opvar' block, their variable names and
% degmat sizes. MMP, 12/02/2026.
pv_setup(H);
pvar s1 s2 s1_dum s2_dum
opvar E;    E.I = [2 3;-1 4];
E.R22{2,2} = s1*s2_dum + s1_dum;    E.R22{1,1} = s1^2*s2;
B = E.C{1};     K = B.kernels;
disp(B.vars.in); disp(B.vars.out); disp(size(K));
for t = 1:numel(K)
    Kp = polynomial(K{t});
    fprintf('cell %d: varname %s | degmat %s | coef %s\n',t,strjoin(Kp.varname(:)',','),mat2str(size(Kp.degmat)),mat2str(size(Kp.coefficient)));
end
end
