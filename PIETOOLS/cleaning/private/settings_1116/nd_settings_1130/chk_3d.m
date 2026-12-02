function chk_3d(label)
% CHK_3D(LABEL) runs one 3-D case of the integration tests of the 'Q'
% forms of PIETOOLS_Hinf_estimator and PIETOOLS_Hinf_control (12/01/2026):
%   pid_est  example 75 (reaction-diffusion, disturbance, y), shipped st:
%            the 'P' form of the pre-edit copy and of the tree, isequaln;
%   q_est    example 75, form 'Q', and the closed loop with L by
%            PIETOOLS_Hinf_gain 'Q';
%   pid_ctl  x_t = Lap x + pi^2 x + b w + b u, b = prod s_k(1-s_k), z =
%            [int x; u], Dirichlet, stripped: 'P' pre against tree;
%   q_ctl    the same plant, form 'Q', and the closed loop with K.
% Rows R3D in the diary chk3d_<LABEL>_diary.log beside this file.
here = fileparts(mfilename('fullpath'));
diary(fullfile(here,['chk3d_' label '_diary.log']));
root = 'C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS';
if ~ispc,   root = '/scratch/mpeet/pietools/nd1130/PIETOOLS';   end
if isempty(which('poslpivar')),  run(fullfile(root,'pietools_path_update.m'));  end
addpath(fullfile(here,'pre'));
warning('off','sopvar:noncanonicalMultiplier');   warning('off','sdopvar:noncanonicalMultiplier');
fprintf('--- chk_3d %s (%s)\n',label,datestr(now,'yyyy-mm-dd HH:MM:SS'));
pvar s1 s2 s3
clear stateNameGenerator
if endsWith(label,'est')
    [PDE,st] = PIETOOLS_PDE_Ex_3D_Reaction_Diffusion_Disturbance(0,{});
else
    s = [s1;s2;s3];     dom = [0,1;0,1;0,1];
    x = pde_var(1,s,dom);   w = pde_var('in',1);    u = pde_var('control',1);   z = pde_var('out',2);
    b = s1*(1-s1)*s2*(1-s2)*s3*(1-s3);
    PDE = [diff(x,'t')==diff(x,s1,2)+diff(x,s2,2)+diff(x,s3,2)+pi^2*x+b*w+b*u;
           z==[int(x,s,dom); u];
           subs(x,s1,0)==0; subs(x,s1,1)==0; subs(x,s2,0)==0; subs(x,s2,1)==0; subs(x,s3,0)==0; subs(x,s3,1)==0];
    st = lpisettings('stripped');
end
PIE = convert_PIETOOLS_PDE(PDE);
st.sop.verbose = true;
est = endsWith(label,'est');
if startsWith(label,'pid')
    if est,     f0 = @PIETOOLS_Hinf_estimator_pre;  f1 = @PIETOOLS_Hinf_estimator;
    else,       f0 = @PIETOOLS_Hinf_control_pre;    f1 = @PIETOOLS_Hinf_control;    end
    t0 = tic;   [~,G0,g0,P0,Z0,i0] = f0(PIE,st);    t_0 = toc(t0);
    t0 = tic;   [~,G1,g1,P1,Z1,i1] = f1(PIE,st);    t_1 = toc(t0);
    same = [isequaln(g0,g1), isequaln(G0,G1), isequaln(P0,P1), isequaln(Z0,Z1), isequaln(i0.shape,i1.shape)];
    fprintf('R3D %s: %s, gam pre %.15g new %.15g; identical [gam G P Z shape] %s; nx %d, m %d; %.1f s, %.1f s\n', ...
        label,i1.status,g0,g1,mat2str(same),i1.shape.nx,i1.shape.m,t_0,t_1);
else
    t0 = tic;
    if est,     [~,G,g,P,Z,info] = PIETOOLS_Hinf_estimator(PIE,st,'Q');
    else,       [~,G,g,P,Z,info] = PIETOOLS_Hinf_control(PIE,st,'Q');  end
    tsyn = toc(t0);     h = info.hist(end);
    fprintf('R3D %s synthesis: %s, gamma %.8g, relres %.2g, eta %.2g, nx %d, m %d, %.1f s, gain %s\n', ...
        label,info.status,g,h.relres,h.eta,info.shape.nx,info.shape.m,tsyn,class(G));
    if isa(G,'opvar')
        PIEc = PIE;
        if est,     PIEc.A = PIE.A + G*PIE.C2;
        else,       PIEc.A = PIE.A + PIE.B2*G;     PIEc.C1 = PIE.C1 + PIE.D12*G;   end
        t0 = tic;   [~,~,gc,ic] = PIETOOLS_Hinf_gain(PIEc,st,'Q');    hc = ic.hist(end);
        fprintf('R3D %s closed loop: %s, bound %.8g (ratio %.4f), relres %.2g, eta %.2g, nx %d, m %d, %.1f s\n', ...
            label,ic.status,gc,gc/g,hc.relres,hc.eta,ic.shape.nx,ic.shape.m,toc(t0));
    end
end
fprintf('--- done (%s)\n',datestr(now,'yyyy-mm-dd HH:MM:SS'));
diary off
end
