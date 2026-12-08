function ub_ex41tune2(H,which)
% UB_EX41TUNE2(H,WHICH) example 41 on the tree H, second batch: WHICH 'degrees'
% varies the degrees and raises of form 'Q' and MOSEK's relaxation of a
% stalled solve (MSK_DPAR_INTPNT_CO_TOL_NEAR_REL, default 1000); WHICH
% 'strict' runs the shipped settings with NEAR_REL 1 and 1000 (for the
% stock tree: whether its certificate rests on the relaxation). Gate of the
% example records: status 'optimal', eta <= 1e-7. MMP, 12/06/2026 (scratch).
ds_setup(H);
evalin('base','clear');     evalin('base','silent_initialize_pde = true;');
[PDE_t,st0] = PIETOOLS_PDE_Ex_Heat_Eq_w_Delayed_Boundary_Input(0,{});
PDE = initialize_PIETOOLS_PDE(PDE_t,true);
PIE = convert_PIETOOLS_PDE(PDE);
nr = 'MSK_DPAR_INTPNT_CO_TOL_NEAR_REL';
switch which
    case 'degrees'
        V = {'deg_Q {[4 2 2],2,1}',      setp(st0,{'lpi','ineq','deg_Q'},{[4 2 2],2,1});
             'deg_Q {[4 2 2],3,1}',      setp(st0,{'lpi','ineq','deg_Q'},{[4 2 2],3,1});
             'deg_Q {[4 2 2],2,2}',      setp(st0,{'lpi','ineq','deg_Q'},{[4 2 2],2,2});
             'deg_Q {[6 3 3],2,2}',      setp(st0,{'lpi','ineq','deg_Q'},{[6 3 3],2,2});
             'max_raise_Q [2 3 0]',      setp(st0,{'lpi','ineq','max_raise_Q'},[2 3 0]);
             'dw_Q 2',                   setp(st0,{'lpi','ineq','dw_Q'},2);
             'deg_Q {[4 2 2],2,1} dw_Q 2', setp(setp(st0,{'lpi','ineq','deg_Q'},{[4 2 2],2,1}),{'lpi','ineq','dw_Q'},2);
             'NEAR_REL 1e4',             setp(st0,{'sos_opts','params',nr},1e4)};
    case 'strict'
        V = {'NEAR_REL 1 (strict)',      setp(st0,{'sos_opts','params',nr},1);
             'NEAR_REL 1000 (default)',  setp(st0,{'sos_opts','params',nr},1000)};
end
for i = 1:size(V,1)
    t0 = tic;
    try
        [~,~,info] = PIETOOLS_stability(PIE,V{i,2},'Q');
        h = info.hist(end);     eta = NaN;  ndv = NaN;
        if isfield(h,'eta'),    eta = h.eta;    end
        if isfield(h,'ndv'),    ndv = h.ndv;    end
        ok = strcmp(info.status,'optimal') && eta<=1e-7;
        fprintf('## %-28s status %-11s eta %.1e dw %d ndv %g mapped %d gate %d  %.1f s\n', ...
                V{i,1},info.status,eta,info.dw,ndv,~isempty(info.unitbox),ok,toc(t0));
    catch ME
        fprintf('## %-28s error %s  %.1f s\n',V{i,1},ME.message,toc(t0));
    end
end
fprintf('## ub_ex41tune2 %s done %s, peak %.2f GB\n',which,char(datetime('now')),ds_peak());
end

function st = setp(st,path,v)
st = setfield(st,path{:},v);
end
