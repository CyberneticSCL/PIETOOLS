function rc50()
% RC50: recertification of the H2 bound of example 50 (PIETOOLS_PDDE_Ex,
% form 'oco', its st) with the bound fixed at 0.87797144*(1+delta), the
% minimum of the library-path solve of 12/03/2026, and Q free (the
% fixed-bound copy PIETOOLS_H2_norm_fix), for delta = 0.1 %, 0.3 %, 1 %,
% 3 %, stopping at the first that passes the gate (status optimal, eta <=
% 1e-7). Export of ndopvar b4924d60 (example 50 and the executive as at
% c4557f5e but the removed dual). MMP, 12/03/2026 (maintainer: "do this").
here = fileparts(mfilename('fullpath'));
H = fullfile(fileparts(here),'platedj','ndopvar','PIETOOLS');
diary(fullfile(here,'diary_rc50.log'));
p = strsplit(path,pathsep);
p = p(startsWith(lower(p),lower('C:\Users\mpeet\OneDrive\Documents\GitHub\PIETOOLS')));
if ~isempty(p),  rmpath(p{:});  end
run(fullfile(H,'pietools_path_update.m'));
addpath(here);
fprintf('## %s\n## %s\n## %s\n',which('PIETOOLS_H2_norm_fix'),which('PIETOOLS_PDDE_Ex'),which('mosekopt'));
evalin('base','clear');     evalin('base','silent_initialize_pde = true;');
[PDE_t,st] = PIETOOLS_PDDE_Ex(0,{});
form = evalin('base','H2_norm_form');
PDE = initialize_PIETOOLS_PDE(PDE_t,true);
PIE = convert_PIETOOLS_PDE(PDE);
g0 = 0.87797144;
fprintf('--- rc50 (%s): form %s, minimum %.8f\n',char(datetime('now')),form,g0);
for d = [1e-3 3e-3 1e-2 3e-2]
    t0 = tic;
    [~,~,~,~,~,info] = PIETOOLS_H2_norm_fix(PIE,st,form,g0*(1+d));
    h = info.aux.hist(end);
    ok = strcmp(h.status,'optimal') && h.eta<=1e-7;
    v = 'refused';  if ok,  v = 'CERTIFIED';  end
    fprintf('RC50 delta %.0e: bound %.8f, status %s, eta %.2e, residual %.1e, %d variables, %d rows, %.1f s -> %s\n', ...
        d,g0*(1+d),h.status,h.eta,h.relres,h.ndv,h.m,toc(t0),v);
    if ok,  break,  end
end
diary off
end
