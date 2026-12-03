function pv_dbg16(H)
% Debug: 2-D I - 0.9 T2'T2/lmax on [0,1]^2 (lam 0.1) at EP 0.099, light
% tier with the weight degree of Pop raised by 0, 1, 2 (lpi.ineq.dw): is
% the certificate residual B (5.0e-4 at dw 0) reduced below 1e-6 S?
% MMP, 12/02/2026.
pv_setup(H);
T = pv_heat(2,{'DD','DD'});     TT = T'*T;  P = eye_opvar(TT) - 0.9*pi^8*TT;
for r = 0:2
    st = lpisettings('light');  st.sop.verbose = false;     st.sop.max_raise = 0;
    st.lpi.ineq.dw = st.lpi.ineq.dw + r;
    t0 = tic;   [~,info] = PIETOOLS_positivity(P,st,0.099);    t = toc(t0);
    fprintf('raise %d: certified %d, status %s, B %.3g, S %.3g, margin %.8g, ndv %d, %.1f s, peak %.2f GB\n', ...
            r,info.certified,info.status,info.B,info.S,info.margin,info.shape.ndv,t,pv_peak());
end
end
