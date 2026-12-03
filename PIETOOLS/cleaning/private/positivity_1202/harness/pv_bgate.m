function pv_bgate(H)
% PV_BGATE(H) the operator-norm gate of PIETOOLS_positivity on the F1x
% cases certified wrongly with the coefficient gate (x002 at d = +1e-3,
% x007 at +1e-3), the same at d = -1e-3, a matrix, the heat operator and
% a 2-D multiplier (no B there). MMP, 12/02/2026.
pv_setup(H);
st = lpisettings('light');  st.sop.verbose = false;
cs = pv_fam('F1x');
for k = [2 7]
    for d = [1e-3 -1e-3]
        c = cs(k);  t = c.truth.lam + d*max(1,abs(c.truth.lam));
        r = pv_target('F1x',sprintf('%s d%+g',c.name,d),c.P,c.truth,t,st,'light');
        if t>=0,    P = c.P;    ep = t;
        else,       P = c.P - t*eye_opvar(c.P);     ep = 0;
        end
        [~,info] = PIETOOLS_positivity(P,st,ep);
        fprintf('    -> %s: certified %d, res %.2g, B %.3g, S %.3g, B/S %.2g, margin %.4g, verdict %s\n', ...
                c.name,info.certified,info.res,info.B,info.S,info.B/max(1,info.S),info.margin,r.verdict);
    end
end
opvar A;    A.P = [2 1;1 3];
[~,info] = PIETOOLS_positivity(A,st,1.3);
fprintf('matrix: certified %d, B %.3g, S %.3g, margin %.4g\n',info.certified,info.B,info.S,info.margin);
T = pv_heat(1,{'DD'});  TT = T'*T;
[~,info] = PIETOOLS_positivity(eye_opvar(TT)-0.9*pi^4*TT,st,0.09);
fprintf('I-0.9pi^4T''T at 0.09: certified %d, B %.3g, S %.3g, margin %.4g\n',info.certified,info.B,info.S,info.margin);
pvar x y;   opvar M;    M.R22{1,1} = 1+x*y;
[~,info] = PIETOOLS_positivity(M,st,0.5);
fprintf('2-D 1+xy at 0.5: certified %d, B %g (NaN expected), res %.2g\n',info.certified,info.B,info.res);
end
