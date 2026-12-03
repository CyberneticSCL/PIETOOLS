function pv_dbg17(H)
% Debug: 2-D I - 0.9 T2'T2/lmax on [0,1]^2 (lam 0.1), light tier, MOSEK
% feasibility and gap tolerances at their defaults and tightened to 1e-10
% and 1e-12: does B (5.0e-4 at the defaults, EP 0.099) fall below 1e-6 S?
% And the false EP 0.101: still refused?
% MMP, 12/02/2026.
pv_setup(H);
T = pv_heat(2,{'DD','DD'});     TT = T'*T;  P = eye_opvar(TT) - 0.9*pi^8*TT;
for tl = [NaN 1e-10 1e-12]
    for ep = [0.099 0.101]
        st = lpisettings('light');  st.sop.verbose = false;     st.sop.max_raise = 0;
        if ~isnan(tl)
            st.sos_opts.params.MSK_DPAR_INTPNT_CO_TOL_PFEAS = tl;
            st.sos_opts.params.MSK_DPAR_INTPNT_CO_TOL_DFEAS = tl;
            st.sos_opts.params.MSK_DPAR_INTPNT_CO_TOL_REL_GAP = tl;
        end
        t0 = tic;   [~,info] = PIETOOLS_positivity(P,st,ep);    t = toc(t0);
        fprintf('tol %g, EP %g: certified %d, status %s, B %.3g, S %.3g, margin %.8g, ep_posed %.8g, %.1f s, peak %.2f GB\n', ...
                tl,ep,info.certified,info.status,info.B,info.S,info.margin,info.ep_posed,t,pv_peak());
    end
end
end
