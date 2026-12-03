function pv_dbg9(H)
% PV_DBG9(H) builds the family G9 without solving.  MMP, 12/02/2026.
pv_setup(H);
cs = pv_fam('G9');
for k = 1:3
    P = cs(k).P;
    fprintf('G9 %s: vars %s, dom %s, lam %.6g, size %s\n',cs(k).name,strjoin(P.vars,','),mat2str(P.dom),cs(k).truth.lam,mat2str(size(P)));
end
end
