function ue_map3d(H)
% UE_MAP3D(H) EXEC_UNITBOX of the tree H on PIEs in 2 and 3 variables
% without a solve: the heat equation u_t = sum u_{s_k s_k} + u, Dirichlet,
% on [0,3]x[1,2] and on [0,3]x[1,2]x[-1,0.5] (some |s_k| > 2, so mapped): the time of the map of the
% PIE (median of 3), its rounding bound, the time of the map back of T and
% A, and the largest relative change of a coefficient of T and A after the
% round trip (map, map back). MMP, 12/03/2026.
ds_setup(H);
pvar t s1 s2 s3
cs = {[0 3;1 2],[s1;s2]; [0 3;1 2;-1 0.5],[s1;s2;s3]};
for i = 1:size(cs,1)
    [d,v] = cs{i,:};
    u = pde_var('state',1,v,d);
    % the equations written out (a loop of [bc; ...] from [] errors in
    % pde_struct/vertcat)
    if numel(v)==2
        PDE = [diff(u,t)==diff(u,s1,2)+diff(u,s2,2)+u;
               subs(u,s1,d(1,1))==0; subs(u,s1,d(1,2))==0; subs(u,s2,d(2,1))==0; subs(u,s2,d(2,2))==0];
    else
        PDE = [diff(u,t)==diff(u,s1,2)+diff(u,s2,2)+diff(u,s3,2)+u;
               subs(u,s1,d(1,1))==0; subs(u,s1,d(1,2))==0; subs(u,s2,d(2,1))==0; subs(u,s2,d(2,2))==0;
               subs(u,s3,d(3,1))==0; subs(u,s3,d(3,2))==0];
    end
    t0 = tic;   evalc('PIE = convert(PDE,''pie'');');     tc = toc(t0);
    PIE = exec_pie(PIE);
    tm = zeros(1,3);
    for k = 1:3,    t0 = tic;   [PIEu,ub] = exec_unitbox(PIE);  tm(k) = toc(t0);   end
    t0 = tic;   [Tb,Ab] = exec_unitbox(ub,PIEu.T,PIEu.A);    tb = toc(t0);
    rT = ds_pos('coef_max',PIE.T - Tb)/ds_pos('coef_max',PIE.T);
    rA = ds_pos('coef_max',PIE.A - Ab)/ds_pos('coef_max',PIE.A);
    nz = 0;
    for f = {'T','A'}
        X = PIE.(f{1});
        for b = 1:numel(X.C),   if isa(X.C{b},'sopvar'),    nz = nz + sum(cellfun(@nnz,X.C{b}.params(:)));  end,    end
    end
    fprintf('  %d-D %s: convert %.1f s; map %.1f ms (median of 3), rounding bound %.2e, %d nonzero coefficients in T and A; map back of T, A %.1f ms; round trip: T %.1e, A %.1e; peak %.2f GB\n', ...
            numel(v),mat2str(d),tc,1e3*median(tm),ub.err,nz,1e3*tb,rT,rA,ds_peak());
end
fprintf('## ue_map3d done %s\n',char(datetime('now')));
end
