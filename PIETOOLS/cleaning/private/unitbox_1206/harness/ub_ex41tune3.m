function ub_ex41tune3(H,which)
% UB_EX41TUNE3(H,WHICH) example 41 on the tree H, third batch, with the
% function-space residual B/S of each certificate (DS_CHECK on the program
% as solved: on the unit box when mapped). WHICH 'degrees': the degrees and
% raises of form 'Q' through st.sop (deg_Q{2}, max_raise_Q, dw_Q) and MOSEK's
% relaxation of a stalled solve (NEAR_REL); 'strict': the shipped settings
% with NEAR_REL 1 and 1000. Gate of the example records: status 'optimal',
% eta <= 1e-7. MMP, 12/06/2026 (scratch).
ds_setup(H);
evalin('base','clear');     evalin('base','silent_initialize_pde = true;');
[PDE_t,st0] = PIETOOLS_PDE_Ex_Heat_Eq_w_Delayed_Boundary_Input(0,{});
PDE = initialize_PIETOOLS_PDE(PDE_t,true);
PIE = convert_PIETOOLS_PDE(PDE);
nr = 'MSK_DPAR_INTPNT_CO_TOL_NEAR_REL';
fprintf('## st0.sop.deg_Q = %s; max_raise_Q = %s; dw_Q = %s\n', ...
        strtrim(evalc('disp(st0.sop.deg_Q)')),mat2str(st0.sop.max_raise_Q),mat2str(st0.sop.dw_Q));
switch which
    case 'degrees'
        V = {'shipped',                  st0;
             'sop.deg_Q{2} = 2',         setc(st0,2,2);
             'sop.deg_Q{2} = 3',         setc(st0,2,3);
             'sop.deg_Q{2} = [2 1 1]',   setc(st0,2,[2 1 1]);
             'sop.deg_Q{2} = [4 2 2]',   setc(st0,2,[4 2 2]);
             'sop.max_raise_Q [2 3 0]',  setp(st0,{'sop','max_raise_Q'},[2 3 0]);
             'NEAR_REL 1e4',             setp(st0,{'sos_opts','params',nr},1e4);
             'NEAR_REL 3e3',             setp(st0,{'sos_opts','params',nr},3e3)};
    case 'strict'
        V = {'NEAR_REL 1 (strict)',      setp(st0,{'sos_opts','params',nr},1);
             'NEAR_REL 1000 (default)',  setp(st0,{'sos_opts','params',nr},1000)};
end
for i = 1:size(V,1)
    t0 = tic;
    try
        [prog,~,info] = PIETOOLS_stability(PIE,V{i,2},'Q');
        h = info.hist(end);     eta = NaN;  ndv = NaN;
        if isfield(h,'eta'),    eta = h.eta;    end
        if isfield(h,'ndv'),    ndv = h.ndv;    end
        mapped = isfield(info,'unitbox') && ~isempty(info.unitbox);
        rel = NaN;
        if any(strcmp(info.status,{'optimal','inaccurate'}))
            try,    c = ds_check(prog,info.aux.Dm,info.aux.Nm,info.aux.Pm);   rel = c.rel;    catch,  end
        end
        ok = strcmp(info.status,'optimal') && eta<=1e-7;
        fprintf('## %-26s status %-11s eta %.1e B/S %.1e dw %d ndv %g mapped %d gate %d  %.1f s\n', ...
                V{i,1},info.status,eta,rel,info.dw,ndv,mapped,ok,toc(t0));
    catch ME
        fprintf('## %-26s error %s  %.1f s\n',V{i,1},ME.message,toc(t0));
    end
end
fprintf('## ub_ex41tune3 %s done %s, peak %.2f GB\n',which,char(datetime('now')),ds_peak());
end

function st = setp(st,path,v)
st = setfield(st,path{:},v);
end

function st = setc(st,k,v)
% entry k (the dimension) of st.sop.deg_Q
st.sop.deg_Q{k} = v;
end
