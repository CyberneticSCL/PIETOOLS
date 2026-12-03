function pv_dbg14(H)
% Debug: PIETOOLS_positivity on the first G9 case, with the stack of any
% error. MMP, 12/02/2026.
pv_setup(H);
cs = pv_fam('G9');  c = cs(1);
st = lpisettings('light');  st.sop.verbose = true;
try
    [~,info] = PIETOOLS_positivity(c.P,st,max(c.truth.lam-0.1,0)); %#ok<ASGLU>
    disp(info)
catch ME
    disp(getReport(ME,'extended'));
end
end
