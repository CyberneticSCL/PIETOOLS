function chk_pid(kind)
% CHK_PID(KIND) checks that the 'P' form of PIETOOLS_Hinf_estimator and
% PIETOOLS_Hinf_control is unchanged by the 'Q' form (12/01/2026): the
% pre-edit copies PIETOOLS_Hinf_*_pre (folder pre/ beside this file, the
% tree of 12/01 15:50) and the tree executives on the same PIE and
% settings, by isequaln of gam, the gain, P, Z and the SDP shape. Rows PID
% in the diary. KIND: '1d' (the plant (a) of test_executives, the 1-D
% library observer and controller examples, light) or '2d' (the 2-D DNDN
% edge observer and the plate controller, example 79, at their shipped
% settings).
here = fileparts(mfilename('fullpath'));
diary(fullfile(here,['chk_pid_' kind '_diary.log']));
root = 'C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS';
if ~ispc,   root = '/scratch/mpeet/pietools/nd1130/PIETOOLS';   end
if isempty(where('poslpivar')),  run(fullfile(root,'pietools_path_update.m'));  end
addpath(fullfile(here,'pre'));
warning('off','sopvar:noncanonicalMultiplier');   warning('off','sdopvar:noncanonicalMultiplier');
fprintf('--- chk_pid %s (%s), pre %s\n',kind,datestr(now,'yyyy-mm-dd HH:MM:SS'),where('PIETOOLS_Hinf_estimator_pre'));
cases = {};
switch kind
    case '1d'
        pvar s t
        clear stateNameGenerator
        x = pde_var(1,s,[0,1]);     w = pde_var('in',1);     u = pde_var('control',1);
        y = pde_var('sense',1);     z = pde_var('out',2);
        PDE = [diff(x,t,1)==diff(x,s,2)+0.5*pi^2*x+(s*(1-s))*w+u;
               z==[int(x,s,[0,1]); u];     y==int(x,s,[0,1]);   subs(x,s,0)==0;  subs(x,s,1)==0];
        PIE = convert_PIETOOLS_PDE(PDE);    st = lpisettings('light');
        cases = {'test (a)','est',PIE,st; 'test (a)','ctl',PIE,st};
        [PIE,st] = lib('PIETOOLS_PDE_Ex_Heat_Eq_with_Observed_Output');                 cases(end+1,:) = {'heat observer','est',PIE,st};
        [PIE,st] = lib('PIETOOLS_PDE_Ex_Reaction_Diffusion_Eq_with_Controlled_Input');  cases(end+1,:) = {'RD controller','ctl',PIE,st};
    case '2d'
        [PIE,st] = lib('PIETOOLS_PDE_Ex_2D_ReactionDiffusion_DNDN_EdgeObserve');        cases(end+1,:) = {'2-D DNDN edge observer','est',PIE,st};
        [PIE,st] = lib('PIETOOLS_PDE_Ex_2D_Plate_Eq_with_Controlled_Input');            cases(end+1,:) = {'2-D plate controller (79)','ctl',PIE,st};
end
for k = 1:size(cases,1)
    [nm,ex,PIE,st] = cases{k,:};    st.sop.verbose = false;
    if strcmp(ex,'est'),    f0 = @PIETOOLS_Hinf_estimator_pre;  f1 = @PIETOOLS_Hinf_estimator;
    else,                   f0 = @PIETOOLS_Hinf_control_pre;    f1 = @PIETOOLS_Hinf_control;    end
    t0 = tic;   [~,G0,g0,P0,Z0,i0] = f0(PIE,st);    t_0 = toc(t0);
    t0 = tic;   [~,G1,g1,P1,Z1,i1] = f1(PIE,st);    t_1 = toc(t0);
    same = [isequaln(g0,g1), isequaln(G0,G1), isequaln(P0,P1), isequaln(Z0,Z1), isequaln(i0.shape,i1.shape)];
    fprintf('PID %s %s: %s, gam pre %.15g new %.15g; identical [gam G P Z shape] %s; form %s; nx %d, m %d; %.1f s, %.1f s\n', ...
        nm,ex,i1.status,g0,g1,mat2str(same),i1.storage_form,i1.shape.nx,i1.shape.m,t_0,t_1);
end
fprintf('--- done (%s)\n',datestr(now,'yyyy-mm-dd HH:MM:SS'));
diary off
end

function [PIE,st] = lib(f)
% [PIE,ST] = LIB(F): the PIE of library example F and its settings (the
% light tier when F returns none).
clear stateNameGenerator
st = lpisettings('light');
no = nargout(f);     % [PDE_t,st] or [PDE_t,PDE_b,st] (1-D library)
if no>=3,   [PDE,~,st] = feval(f,0,{});   elseif no==2,   [PDE,st] = feval(f,0,{});   else,   PDE = feval(f,0,{});    end
PIE = convert_PIETOOLS_PDE(PDE);
end

function p = where(f)
% P = WHERE(F): the path of F (WHICH, which the input name shadows).
p = which(f);
end
