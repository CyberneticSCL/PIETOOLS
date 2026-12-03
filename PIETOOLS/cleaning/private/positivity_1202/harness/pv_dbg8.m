function pv_dbg8(H)
% PV_DBG8(H) builds the families G7, G8, F1x (first 5), F6x (first 3)
% without solving and prints their variables, sizes, self-adjointness and
% truths. MMP, 12/02/2026.
pv_setup(H);
for f = {'G7','G8'}
    cs = pv_fam(f{1});
    for k = 1:numel(cs)
        P = cs(k).P;
        fprintf('%s %s: vars %s, dom %s, P==P'' %d, lam %.6g\n',f{1},cs(k).name,strjoin(P.vars,','),mat2str(P.dom),P==P',cs(k).truth.lam);
    end
end
end
