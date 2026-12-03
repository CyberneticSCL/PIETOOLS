function pv_gate_check(H)
% PV_GATE_CHECK(H) the residual gate of PIETOOLS_positivity on the F1 case
% m36 at d = +1e-5 (status 'optimal' at eta 1 before the gate), its
% neighbours d = -1e-5, -1e-3, and the matrix A01 at d = -1e-5.
% MMP, 12/02/2026.
pv_setup(H);
st = lpisettings('light');  st.sop.verbose = false;
cs = pv_fam('F1');  c = cs(36);
for d = [1e-5 -1e-5 -1e-3]
    r = pv_target('F1',sprintf('%s d%+g',c.name,d),c.P,c.truth,c.truth.lam + d*max(1,abs(c.truth.lam)),st,'light');
    fprintf('    -> certified %d, verdict %s\n',r.certified,r.verdict);
end
[~,info] = PIETOOLS_positivity(c.P - (c.truth.lam - 1e-5*max(1,abs(c.truth.lam)))*eye_opvar(c.P),st,0);
fprintf('m36 d-1e-5 info.res %.3g certified %d, Pop empty %d\n',info.res,info.certified,isempty(info.Pop));
[~,info] = PIETOOLS_positivity(c.P - (c.truth.lam + 1e-5*max(1,abs(c.truth.lam)))*eye_opvar(c.P),st,0);
fprintf('m36 d+1e-5 info.res %.3g certified %d, status %s, Pop empty %d\n',info.res,info.certified,info.status,isempty(info.Pop));
end
