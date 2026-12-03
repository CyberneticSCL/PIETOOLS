function pv_dbg6(H)
% PV_DBG6(H) builds the families G6 and K5 without solving and prints
% their variables, sizes and self-adjointness. MMP, 12/02/2026.
pv_setup(H);
cs = pv_fam('G6');
for k = 1:3
    P = cs(k).P;
    fprintf('G6 %s: vars %s, size %s, P==P'' %d, lam_gal %.6g\n',cs(k).name,strjoin(P.vars,','),mat2str(size(P)),P==P',cs(k).truth.lam_gal);
end
end
