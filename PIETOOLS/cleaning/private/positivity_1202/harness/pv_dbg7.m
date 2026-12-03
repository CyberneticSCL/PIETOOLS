function pv_dbg7(H)
% PV_DBG7(H) reproduces the error of family F7 (an operator on R^n alone)
% with its stack. MMP, 12/02/2026.
pv_setup(H);
st = lpisettings('light');  st.sop.verbose = false;
A = [2 1 0 0;1 3 0 0;0 0 1 0.5;0 0 0.5 2];
opvar P;    P.P = A;
fprintf('P: size %s, vars %d, dims out %s\n',mat2str(size(P)),numel(P.vars),mat2str(P.dim_out));
steps = {@() eye_opvar(P), @() P - 0.5*eye_opvar(P), @() PIETOOLS_positivity(P,st,0.5)};
for k = 1:numel(steps)
    try
        steps{k}();     fprintf('step %d ok\n',k);
    catch ME
        fprintf('step %d error:\n%s\n',k,getReport(ME,'extended','hyperlinks','off'));
    end
end
end
