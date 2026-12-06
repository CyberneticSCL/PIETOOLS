function ctl(which_)
% CTL(WHICH): soundness controls of the certified settings of 12/03/2026: each
% test with its bound FIXED BELOW the true value, which a sound LPI must
% refuse (status not optimal, or eta above 1e-7).
%   '80': gain of example 80 at dD 2 fixed at 0.090 (modal value 0.0937489);
%   '50': H2 norm of example 50 at dD 1 fixed at 0.790 (reference 0.802197,
%         h2ref50.m), through the fixed-bound copy PIETOOLS_H2_norm_fix;
%   '77': gain of example 77 at dD 1 fixed at 0.210 (modal value 0.21612).
% Tree 'final' (the patched 50 and 80 files) for 50 and 80; 'ndopvar' for 77.
% MMP, 12/03/2026.
here = fileparts(mfilename('fullpath'));
tree = 'final';  if strcmp(which_,'77'),  tree = 'ndopvar';  end
H = fullfile(fileparts(here),'platedj',tree,'PIETOOLS');
diary(fullfile(here,'logs',['ctl_' which_ '.log']));
p = strsplit(path,pathsep);
p = p(startsWith(lower(p),lower('C:\Users\mpeet\OneDrive\Documents\GitHub\PIETOOLS')));
if ~isempty(p),  rmpath(p{:});  end
run(fullfile(H,'pietools_path_update.m'));
addpath(here);  addpath(fullfile(fileparts(here),'c1541'));     % PIETOOLS_H2_norm_fix
evalin('base','clear');     evalin('base','silent_initialize_pde = true;');
switch which_
    case '80',  fn = 'PIETOOLS_PDE_Ex_2D_Wave_Eq_Disturbance';  g = 0.090;
    case '50',  fn = 'PIETOOLS_PDDE_Ex';                        g = 0.790;
    case '77',  fn = 'PIETOOLS_PDE_Ex_2D_Plate_Eq_Hinged';      g = 0.210;
end
fprintf('### ctl %s (%s): %s, bound fixed at %g; file %s\n',which_,char(datetime('now')),fn,g,which(fn));
[PDE_t,st] = feval(fn,0,{});
fprintf('### st.lpi.ineq.dD = %s\n',mat2str(st.lpi.ineq.dD));
PDE = initialize_PIETOOLS_PDE(PDE_t,true);     PIE = convert_PIETOOLS_PDE(PDE);
t0 = tic;
if strcmp(which_,'50')
    [prog,~,~,~,~,info] = PIETOOLS_H2_norm_fix(PIE,st,'oco',g);
else
    [prog,~,~,info] = PIETOOLS_Hinf_gain(PIE,st,'Q',g);
end
if isfield(info,'hist') && ~isempty(info.hist),  h = info.hist(end);  else,  h = info.aux.hist(end);  end
fr = NaN;   if isfield(prog,'solinfo'),  fr = prog.solinfo.info.feasratio;  end
ok = strcmp(h.status,'optimal') && h.eta<=1e-7;
v = 'REFUSED (sound)';  if ok,  v = 'CERTIFIED: FALSE CERTIFICATE';  end
fprintf('CTL %s: bound %g, status %s, eta %.2e, feasratio %.3f, %d variables, %.1f s -> %s\n', ...
    which_,g,h.status,h.eta,fr,h.ndv,toc(t0),v);
diary off
end
