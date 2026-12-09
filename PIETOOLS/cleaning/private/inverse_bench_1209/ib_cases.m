function C = ib_cases(name)
% C = IB_CASES() lists the benchmark cases of the getController /
% getObserver comparison ('inv' vs 'qp'); C = IB_CASES(NAME) returns the
% case NAME with its PIE and settings built.
%
% Each case: name, dim (1 or 2), kind ('ctrl' or 'est'), exec ('Hinf' or
% 'H2'), src (where it comes from), and, when built, PIE and st.
%
% Sources: manual snippets (Ch2, Ch5, Ch6, Ch7), demos (5, 6, 7, 12), the
% PDE library (examples 27-32, 48, 51, 52, 78, 79) and the DDE library
% (Hinf control and estimator blocks).
%
% DB, 12/09/2026: Initial coding.

L = {
 % name           dim kind   exec   src
 'ch2_odepde'      1 'ctrl' 'Hinf' 'manual Ch2 2.2.4 (ODE-PDE, heavy)'
 'ch5_pie3_ctrl'   1 'ctrl' 'Hinf' 'manual Ch5 5.6.3 PIE3'
 'ch5_pie3_est'    1 'est'  'Hinf' 'manual Ch5 5.6.3 PIE3'
 'ch6_dde_B3'      1 'ctrl' 'Hinf' 'manual Ch6 6.4.5 = DDE lib Ex B.3 (2 delays)'
 'demo5_est'       1 'est'  'Hinf' 'DEMO5 (lam = 4)'
 'demo6_ctrl'      1 'ctrl' 'Hinf' 'DEMO6 (lam = 5)'
 'demo7_ctrl'      1 'ctrl' 'Hinf' 'DEMO7 (lam = 5), controller'
 'demo7_est'       1 'est'  'Hinf' 'DEMO7 (lam = 5), observer'
 'pde27_est'       1 'est'  'Hinf' 'PDE lib 27 transport, observed output'
 'pde28_est'       1 'est'  'Hinf' 'PDE lib 28 heat, observed output'
 'pde29_ctrl'      1 'ctrl' 'Hinf' 'PDE lib 29 reaction-diffusion, controlled input'
 'pde30_ctrl'      1 'ctrl' 'Hinf' 'PDE lib 30 reaction-diffusion, boundary ODE control'
 'pde31_ctrl'      1 'ctrl' 'Hinf' 'PDE lib 31 Euler-Bernoulli beam, control'
 'pde32_ctrl'      1 'ctrl' 'Hinf' 'PDE lib 32 wave, boundary ODE control'
 'pde51_est'       1 'est'  'H2'   'PDE lib 51 unstable reaction-diffusion (H2 estimator)'
 'pde52_ctrl'      1 'ctrl' 'H2'   'PDE lib 52 unstable reaction-diffusion (H2 controller)'
 'dde_ex3_ctrl'    1 'ctrl' 'Hinf' 'DDE lib control Ex 3 (tau = 2, veryheavy)'
 'dde_B2_ctrl'     1 'ctrl' 'Hinf' 'DDE lib control Ex B.2'
 'dde_est1_12'     1 'est'  'Hinf' 'DDE lib estimator Ex 1 of [12]'
 'dde_est2_12'     1 'est'  'Hinf' 'DDE lib estimator Ex 2 of [12]'
 'dde_est3_12'     1 'est'  'Hinf' 'DDE lib estimator Ex 3 of [12] (2 delays)'
 'dde_est2_10'     1 'est'  'Hinf' 'DDE lib estimator Ex 2 of [10] (2 delays)'
 'demo12_2d_ctrl'  2 'ctrl' 'Hinf' 'DEMO12 2-D reaction-diffusion control'
 'ch7_2d_est_int'  2 'est'  'Hinf' 'manual Ch7 2-D PDE, y = int over s2 (R^1 output)'
 'ch7_2d_est_L2'   2 'est'  'Hinf' 'manual Ch7 2-D PDE, y = x(s1,1) in L2[s1]'
 'pde48_2d_est'    2 'est'  'Hinf' 'PDE lib 48 2-D reaction-diffusion, edge observation'
 'pde78_2d_est'    2 'est'  'Hinf' 'PDE lib 78 2-D plate, observed output'
 'pde79_2d_ctrl'   2 'ctrl' 'Hinf' 'PDE lib 79 2-D plate, controlled input'
};
C = cell2struct(L,{'name','dim','kind','exec','src'},2);
if nargin==0,   return,     end
C = C(strcmp({C.name},name));
if isempty(C),  error('ib_cases:name','Unknown case %s.',name);  end
[C.PIE,C.st] = build(name);
end


function [PIE,st] = build(name)
% [PIE,ST] = BUILD(NAME) the PIE and settings of case NAME.
st = lpisettings('light');
clear stateNameGenerator
switch name
    case 'ch2_odepde'
        pvar t s
        x = pde_var();  phi = pde_var(2,s,[0,1]);
        w = pde_var('in');  u = pde_var('control');  z = pde_var('out',2);
        c = 1;  b = .01;
        PDE = [diff(x,t,1)==-x+u
               diff(phi,t,1)==[0 1; c^2 0]*diff(phi,s,1)+[0;s]*w+[0 0;0 -b]*phi
               z==[int([1 0]*phi,s,[0,1]); u]
               [0 1]*subs(phi,s,0)==0
               [1 0]*subs(phi,s,1)==x];
        PIE = convert(initialize(PDE),'pie');
        st = lpisettings('heavy');
    case {'ch5_pie3_ctrl','ch5_pie3_est'}
        pvar s s_dum
        v = pde_var(1,s,[0,1]);  w = pde_var();  u = pde_var();
        T = get_op(-int(s_dum*v(s_dum),s_dum,[0,s]) - int(s*v(s_dum),s_dum,[s,1]));
        C1 = get_op(int((0.5*s^2-s)*v,s,[0,1]));
        C2 = get_op(-int(s*v,s,[0,1]));
        A = get_op(0.5*v);
        B1 = get_op(s*(2-s)*w,v);   B2 = get_op(s*u,v);
        D12 = get_op(u);
        PIE = piess(T,A,{B1,B2},{C1;C2},{0,D12;0,0});
    case 'ch6_dde_B3'
        DDE = struct();
        DDE.A0 = [-1 2;0 1];  DDE.Ai{1} = [.6 -.4; 0 0];  DDE.Ai{2} = [0 0; 0 -.5];
        DDE.B1 = [1;1];  DDE.B2 = [0;1];  DDE.C1 = [1 0;0 1;0 0];  DDE.D12 = [0;0;.1];
        DDE.tau = [1,2];
        PIE = convert_PIETOOLS_DDE(DDE,'pie');
    case {'demo5_est','demo6_ctrl','demo7_ctrl','demo7_est'}
        pvar t s
        x = pde_var(1,s,[0,1]);  w = pde_var('in');
        switch name
            case 'demo5_est'
                lam = 4;  z = pde_var('out');  y = pde_var('sense');
                PDE = [diff(x,t)==diff(x,s,2)+lam*x+w; z==int(x,s,[0,1])+w; y==subs(x,s,1);
                       subs(x,s,0)==0; subs(diff(x,s),s,1)==0];
            case 'demo6_ctrl'
                lam = 5;  z = pde_var('out',2);  u = pde_var('control');
                PDE = [diff(x,t)==diff(x,s,2)+lam*x+s*w+s*u; z==[int(x,s,[0,1])+w; u];
                       subs(x,s,0)==0; subs(diff(x,s),s,1)==0];
            otherwise
                lam = 5;  z = pde_var('out',2);  u = pde_var('control');  y = pde_var('sense');
                PDE = [diff(x,t)==diff(x,s,2)+lam*x+s*w+s*u; z==[int(x,s,[0,1]); u];
                       y==subs(x,s,1); subs(x,s,0)==0; subs(diff(x,s),s,1)==0];
                st = lpisettings('heavy');
        end
        PIE = convert(initialize(PDE),'pie');
    case 'pde27_est',   [PIE,st] = lib('PIETOOLS_PDE_Ex_Transport_Eq_with_Observed_Output');
    case 'pde28_est',   [PIE,st] = lib('PIETOOLS_PDE_Ex_Heat_Eq_with_Observed_Output');
    case 'pde29_ctrl',  [PIE,st] = lib('PIETOOLS_PDE_Ex_Reaction_Diffusion_Eq_with_Controlled_Input');
    case 'pde30_ctrl',  [PIE,st] = lib('PIETOOLS_PDE_Ex_Reaction_Diffusion_Boundary_ODE_Control');
    case 'pde31_ctrl',  [PIE,st] = lib('PIETOOLS_PDE_Ex_Euler_Bernoulli_Beam_with_Control');
    case 'pde32_ctrl',  [PIE,st] = lib('PIETOOLS_PDE_Ex_Wave_Eq_Boundary_ODE_Control');
    case 'pde51_est',   [PIE,st] = lib('PIETOOLS_PDE_Ex_Unstable_ReactionDiffusion');
    case 'pde52_ctrl',  [PIE,st] = lib('PIETOOLS_PDE_Ex_Unstable_ReactionDiffusion_Control');
    case 'pde48_2d_est',[PIE,st] = lib('PIETOOLS_PDE_Ex_2D_ReactionDiffusion_DNDN_EdgeObserve');
    case 'pde78_2d_est',[PIE,st] = lib('PIETOOLS_PDE_Ex_2D_Plate_Eq_with_Observed_Output');
    case 'pde79_2d_ctrl',[PIE,st] = lib('PIETOOLS_PDE_Ex_2D_Plate_Eq_with_Controlled_Input');
    case 'dde_ex3_ctrl'
        DDE = struct('A0',[0 0;0 1],'B1',[1;1],'B2',[0;1],'C1',[0 1;0 0],'D12',[0;.1],'tau',2);
        DDE.Ai{1} = [-1 -1; 0 -.9];
        PIE = convert_PIETOOLS_DDE(DDE,'pie');
        st = lpisettings('veryheavy');
        st.lpi.pos.len_inc{1} = 2;  st.lpi.pos.len_com{1} = 3;  st.lpi.pos.len_sos{1} = [2;3;4];
        st.lpi.ineq.dD = 0;     st.lpi.var.deg{1} = [0 6 6];
    case 'dde_B2_ctrl'
        DDE = struct('A0',[2 1;0 -1],'B1',[-.5;1],'B2',[3;1],'C1',[1 -.5;0 0],'D12',[0;1],'tau',.3);
        DDE.Ai{1} = [-1 0; -1 1];
        PIE = convert_PIETOOLS_DDE(DDE,'pie');
        st = lpisettings('stripped');
        st.lpi.pos.len_inc{1} = 1;  st.lpi.pos.len_com{1} = 1;  st.lpi.var.deg{1} = [0 2 2];  st.sop.dw_P = 0;
    case 'dde_est1_12'
        DDE = struct('A0',[-3 4;2 0],'B1',eye(2),'C1',eye(2),'C2',[0 7],'tau',.3);
        DDE.Ai{1} = [0 0; 1 0];
        PIE = convert_PIETOOLS_DDE(DDE,'pie');
        st = lpisettings('stripped');
        st.lpi.pos.len_inc{1} = 1;  st.lpi.pos.len_com{1} = 1;  st.lpi.pos.len_sos{1} = [2;2;1];
        st.lpi.ineq.dD = 0;     st.lpi.var.deg{1} = [0 2 2];    st.sop.dw_P = 0;
    case {'dde_est2_12','dde_est3_12'}
        DDE = struct('A0',[0 0;0 1],'B1',eye(2),'C1',[1 0],'C2',[0 1]);
        if strcmp(name,'dde_est2_12')
            DDE.Ai{1} = [-1 -1; 0 .9];  DDE.tau = 1;
        else
            DDE.Ai{1} = [-1 -1; 0 .9]/2;  DDE.Ai{2} = [-1 -1; 0 .9]/2;  DDE.tau = [.5 1];
        end
        PIE = convert_PIETOOLS_DDE(DDE,'pie');
        st = lpisettings('stripped');
        st.lpi.pos.len_com{1} = 1;  st.lpi.pos.len_sos{1} = [2;1;2];
        st.lpi.ineq.dD = 0;     st.lpi.var.deg{1} = [0 2 2];
        if strcmp(name,'dde_est3_12'),  st.sop.dw_P = 0;    end
    case 'dde_est2_10'
        DDE = struct('A0',[0 3;-4 -5],'B1',[-.4545 0;0 .9090],'C1',[0 100],'C2',[0 100],'D21',[1 1],'tau',[.3 .5]);
        DDE.Ai{1} = [-.1 0; .2 -.2];  DDE.Ai{2} = [0 .1; -.2 -.3];
        DDE.C2i{1} = [0 10];  DDE.C2i{2} = [0 2];
        PIE = convert_PIETOOLS_DDE(DDE,'pie');
        st = lpisettings('stripped');
        st.lpi.ineq.dD = 0;     st.lpi.var.deg{1} = [1 2 2];
    case 'demo12_2d_ctrl'
        pvar s1 s2
        c1 = 1; c2 = 1; lam = 2*pi^2+1;
        x = pde_var(1,[s1;s2],[0,1;0,1]);  u = pde_var('control',1);
        w = pde_var('in');  z = pde_var('out',2);
        b = s1*(1-s1)*s2*(1-s2);
        PDE = [diff(x,'t')==lam*x+c1*diff(x,s1,2)+c2*diff(x,s2,2)+b*u+b*w;
               z==[int(x,[s1;s2],[0,1;0,1]); u];
               subs(x,s1,0)==0; subs(x,s1,1)==0; subs(x,s2,0)==0; subs(x,s2,1)==0];
        PIE = convert(initialize(PDE),'pie');
    case {'ch7_2d_est_int','ch7_2d_est_L2'}
        pvar s1 s2 t
        x = pde_var(1,[s1;s2],[0,1;-1,1]);  w = pde_var('in');  z = pde_var('out');
        if strcmp(name,'ch7_2d_est_L2')
            y = pde_var('sense',1,s1,[0,1]);   yeq = y==subs(x,s2,1);
        else
            y = pde_var('sense');               yeq = y==int(x,[s1;s2],[0,1;-1,1]);
        end
        PDE = [diff(x,t)==diff(x,s1,2)+diff(x,s2,2)+4*x+s1*(1-s1)*(s2+1)*(3-s2)*w;
               z==int(x,[s1;s2],[0,1;-1,1])+w;  yeq;
               subs(x,s1,0)==0; subs(x,s1,1)==0; subs(x,s2,-1)==0; subs(diff(x,s2),s2,1)==0];
        PIE = convert(initialize(PDE),'pie');
    otherwise
        error('ib_cases:build','No builder for %s.',name);
end
end


function [PIE,st] = lib(fname)
% [PIE,ST] = LIB(FNAME) the PIE of the PDE library file FNAME and its st.
st = [];
if nargout(fname)==3,   [PDE,~,st] = feval(fname,0,{});
else,                   [PDE,st] = feval(fname,0,{});
end
if isempty(st),     st = lpisettings('light');  end
if isstruct(PDE),   PDE = pde_struct(PDE);  end     % term format as a plain struct
PIE = convert(initialize(PDE),'pie');
end
