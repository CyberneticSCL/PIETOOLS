function ub_tfr(H,nears)
% UB_TFR(H,NEARS) PIETOOLS_PDE_Ex_Damped_Wave_Interior_Delay_Riemann_Fridman on
% the tree H through PIETOOLS_stability with the form and settings the
% example ships, for each NEAR_REL in NEARS (MOSEK's relaxation of a stalled
% solve; default 1000), with B/S (DS_CHECK on the program as solved).
% MMP, 12/06/2026 (scratch).
ds_setup(H);
evalin('base','clear');     evalin('base','silent_initialize_pde = true;');
evalin('base','stability_form = '''';');
[PDE_t,st0] = PIETOOLS_PDE_Ex_Damped_Wave_Interior_Delay_Riemann_Fridman(0,{});
form = evalin('base','stability_form');     if isempty(form),   form = 'P';     end
PDE = initialize_PIETOOLS_PDE(PDE_t,true);
PIE = convert_PIETOOLS_PDE(PDE);
fprintf('## PIE dom %s, form %s\n',mat2str(PIE.dom),form);
for nr = nears
    st = st0;   st.sos_opts.params.MSK_DPAR_INTPNT_CO_TOL_NEAR_REL = nr;
    t0 = tic;
    try
        [prog,~,info] = PIETOOLS_stability(PIE,st,form);
        h = info.hist(end);     eta = NaN;  ndv = NaN;
        if isfield(h,'eta'),    eta = h.eta;    end
        if isfield(h,'ndv'),    ndv = h.ndv;    end
        rel = NaN;
        if any(strcmp(info.status,{'optimal','inaccurate'}))
            try,    c = ds_check(prog,info.aux.Dm,info.aux.Nm,info.aux.Pm);   rel = c.rel;    catch,  end
        end
        mapped = isfield(info,'unitbox') && ~isempty(info.unitbox);
        fprintf('## NEAR_REL %-6g status %-11s eta %.1e B/S %.1e dw %d ndv %g mapped %d  %.1f s\n', ...
                nr,info.status,eta,rel,info.dw,ndv,mapped,toc(t0));
    catch ME
        fprintf('## NEAR_REL %-6g error %s  %.1f s\n',nr,ME.message,toc(t0));
    end
end
fprintf('## ub_tfr done %s, peak %.2f GB\n',char(datetime('now')),ds_peak());
end
