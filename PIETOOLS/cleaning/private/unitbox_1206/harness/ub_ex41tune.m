function ub_ex41tune(H)
% UB_EX41TUNE(H) settings for example 41 (PIETOOLS_PDE_Ex_Heat_Eq_w_Delayed_Boundary_Input,
% PIE on [0,1]x[1,2]) on the tree H with the unit-box map: PIETOOLS_stability over
% variants of tier, form, MOSEK tolerances, slack lift, simplification and margins.
% Gate of the example records: status 'optimal' and eta <= 1e-7. One line '## ...'
% per variant. MMP, 12/06/2026 (scratch).
ds_setup(H);
evalin('base','clear');     evalin('base','silent_initialize_pde = true;');
[PDE_t,st0] = PIETOOLS_PDE_Ex_Heat_Eq_w_Delayed_Boundary_Input(0,{});
PDE = initialize_PIETOOLS_PDE(PDE_t,true);
PIE = convert_PIETOOLS_PDE(PDE);
L = lpisettings('light');   Hv = lpisettings('heavy');  VH = lpisettings('veryheavy');
V = {'light (shipped)',      st0,                                   'Q';
     'light tol 1e-10',      tol(st0,1e-10),                        'Q';
     'light tol 1e-12',      tol(st0,1e-12),                        'Q';
     'light simplify',       setp(st0,{'sos_opts','simplify'},1),   'Q';
     'light dD 1',           setp(st0,{'lpi','ineq','dD'},1),       'Q';
     'light dD 1 tol 1e-10', tol(setp(st0,{'lpi','ineq','dD'},1),1e-10), 'Q';
     'light solve dual',     setp(st0,{'sos_opts','params','MSK_IPAR_INTPNT_SOLVE_FORM'},'MSK_SOLVE_DUAL'), 'Q';
     'light epneg 1e-2',     setp(st0,{'epneg'},1e-2),              'Q';
     'light eppos 1e-6',     setp(st0,{'eppos'},1e-6),              'Q';
     'heavy',                Hv,                                    'Q';
     'heavy tol 1e-10',      tol(Hv,1e-10),                         'Q';
     'veryheavy',            VH,                                    'Q';
     'light P',              L,                                     'P';
     'heavy P',              Hv,                                    'P';
     'light Pd',             L,                                     'Pd';
     'stripped',             lpisettings('stripped'),               'Q'};
for i = 1:size(V,1)
    t0 = tic;
    try
        [~,~,info] = PIETOOLS_stability(PIE,V{i,2},V{i,3});
        h = info.hist(end);     eta = NaN;  ndv = NaN;  m = NaN;
        if isfield(h,'eta'),    eta = h.eta;    end
        if isfield(h,'ndv'),    ndv = h.ndv;    end
        if isfield(h,'m'),      m = h.m;        end
        ok = strcmp(info.status,'optimal') && eta<=1e-7;
        fprintf('## %-22s %-3s status %-11s eta %.1e dw %d ndv %g m %g mapped %d gate %d  %.1f s\n', ...
                V{i,1},V{i,3},info.status,eta,info.dw,ndv,m,~isempty(info.unitbox),ok,toc(t0));
    catch ME
        fprintf('## %-22s %-3s error %s  %.1f s\n',V{i,1},V{i,3},ME.message,toc(t0));
    end
end
fprintf('## ub_ex41tune done %s, peak %.2f GB\n',char(datetime('now')),ds_peak());
end

function st = tol(st,v)
% MOSEK feasibility and gap tolerances at v
for f = {'MSK_DPAR_INTPNT_CO_TOL_PFEAS','MSK_DPAR_INTPNT_CO_TOL_DFEAS','MSK_DPAR_INTPNT_CO_TOL_REL_GAP'}
    st.sos_opts.params.(f{1}) = v;
end
end

function st = setp(st,path,v)
% st.(path{1}).(path{2})... = v
st = setfield(st,path{:},v);
end
