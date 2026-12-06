function rc77(gmin)
% RC77(GMIN): the gain of example 77 (PIETOOLS_PDE_Ex_2D_Plate_Eq_Hinged, the
% edited copy with st.lpi.ineq.dD = 1, form 'Q') with the bound fixed at
% GMIN*(1+delta) and Q free (PIETOOLS_Hinf_gain with its 4th input), for
% delta = 1 % (certified on 12/02), then 3 % if refused; gate: status
% optimal and eta <= 1e-7; feasratio reported. Export of ndopvar b4924d60.
% MMP, 12/03/2026 (maintainer: "apply dD = 1 to example 77").
here = fileparts(mfilename('fullpath'));
H = fullfile(fileparts(here),'platedj','ndopvar','PIETOOLS');
diary(fullfile(here,'diary_rc77.log'));
p = strsplit(path,pathsep);
p = p(startsWith(lower(p),lower('C:\Users\mpeet\OneDrive\Documents\GitHub\PIETOOLS')));
if ~isempty(p),  rmpath(p{:});  end
run(fullfile(H,'pietools_path_update.m'));
fprintf('## %s\n## %s\n',which('PIETOOLS_Hinf_gain'),which('PIETOOLS_PDE_Ex_2D_Plate_Eq_Hinged'));
evalin('base','clear');     evalin('base','silent_initialize_pde = true;');
[PDE_t,st] = PIETOOLS_PDE_Ex_2D_Plate_Eq_Hinged(0,{});
fprintf('--- rc77 (%s): dD %s, minimum %.8f\n',char(datetime('now')),mat2str(st.lpi.ineq.dD),gmin);
PDE = initialize_PIETOOLS_PDE(PDE_t,true);
PIE = convert_PIETOOLS_PDE(PDE);
for d = [1e-2 3e-2]
    t0 = tic;
    [prog,~,~,info] = PIETOOLS_Hinf_gain(PIE,st,'Q',gmin*(1+d));
    if isfield(info,'hist') && ~isempty(info.hist),  h = info.hist(end);  else,  h = info.aux.hist(end);  end
    fr = NaN;   if isfield(prog,'solinfo'),  fr = prog.solinfo.info.feasratio;  end
    ok = strcmp(h.status,'optimal') && h.eta<=1e-7;
    v = 'refused';  if ok,  v = 'CERTIFIED';  end
    fprintf('RC77 delta %.0e: bound %.8f, status %s, eta %.2e, residual %.1e, feasratio %.3f, %d variables, %d rows, %.1f s -> %s\n', ...
        d,gmin*(1+d),h.status,h.eta,h.relres,fr,h.ndv,h.m,toc(t0),v);
    if ok,  break,  end
end
diary off
end
