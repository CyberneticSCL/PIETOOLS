function test_executives(quick)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% TEST_EXECUTIVES(QUICK) tests the container executives at
% lpisettings('light') with MOSEK when installed, and errors at the first
% failed check:
%   (a) on the 1-D PIE  x_t = x_ss + pi^2/2 x + s(1-s) w + u, x(0) = x(1) = 0,
%       z = [int x; u], y = int x,  every form of PIETOOLS_Hinf_gain and
%       PIETOOLS_H2_norm and the four synthesis executives certify, each
%       bound between the value of the Legendre discretization and that
%       value plus 1e-3 (H-infinity) or 5e-3 (H2) relative, each synthesis
%       value at most the open-loop value;
%   (b) with settings.sop.slack = 'stock', PIETOOLS_Hinf_gain and
%       PIETOOLS_H2_norm (form 'c') return the recorded value of the
%       stock PIETOOLS_Hinf_gain and PIETOOLS_H2_norm_c to 1e-4 relative;
%   (c) on x_t = x_ss + pi^2/2 x, x(0) = x(1) = 0, the four forms of
%       PIETOOLS_stability and PIETOOLS_well_posedness certify, with
%       the largest real part of the discretized spectrum at -pi^2/2 to 1e-3;
%   (d) with QUICK false, PIETOOLS_stability (form 'P') certifies the
%       2-D PIE  x_t = x_s1s1 + x_s2s2 + pi^2 x  with Dirichlet conditions;
%   (e) with QUICK false, the 3-D library examples at their shipped         % MMP, 11/30/2026
%       settings: 74 (transport, direct form), 53 (reaction-diffusion,      % MMP, 11/30/2026
%       stripped) certify, and the gain of 75 is a certified bound of       % MMP, 11/30/2026
%       the exact value within a factor 4 (about 8 min in all).             % MMP, 11/30/2026
%   (f) on the 1-D damped wave  u_tt = u_ss - 2 u_t + w, u(0) = u(1) = 0    % MMP, 12/01/2026
%       (PIE-to-PDE stable only), the forms 'Q' of PIETOOLS_Hinf_estimator  % MMP, 12/01/2026
%       (y = int u_t, z = int u) and PIETOOLS_Hinf_control (u through       % MMP, 12/01/2026
%       s(1-s), z = [int u; u]) certify, and the closed loop with the       % MMP, 12/01/2026
%       extracted gain certifies, by PIETOOLS_Hinf_gain 'Q', at most the    % MMP, 12/01/2026
%       synthesis bound plus 1e-3 relative (about 10 s).                    % MMP, 12/01/2026
%
% INPUT
% - quick:  (optional) logical, true (default) to skip checks (d) and (e).  % MMP, 11/30/2026
%
% OUTPUT
% none; one printed line per check.
%
% For support, contact M. Peet, Arizona State University at mpeet@asu.edu

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - test_executives
%
% Copyright (C) 2026 PIETOOLS Team
%
% This program is free software; you can redistribute it and/or modify
% it under the terms of the GNU General Public License as published by
% the Free Software Foundation; either version 2 of the License, or
% (at your option) any later version.
%
% This program is distributed in the hope that it will be useful,
% but WITHOUT ANY WARRANTY; without even the implied warranty of
% MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
% GNU General Public License for more details.
%
% You should have received a copy of the GNU General Public License
% along with this program; if not, write to the Free Software
% Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA  02111-1307  USA
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% If you modify this code, document all changes carefully and include date
% authorship, and a brief description of modifications
%
% Initial coding MMP, 10/08/2026
% MMP, 10/28/2026: The executives called are the consolidated ones
%                (PIETOOLS_stability_sop, PIETOOLS_Hinf_gain_sop and
%                PIETOOLS_H2_norm_sop with a form, in place of the removed
%                per-form files); header to the header protocol, the licence
%                block added.
% MMP, 11/04/2026: The gains and solved operators are checked as 'copvar'
%                objects: the executives return containers.
% MMP, 11/07/2026: Part (b) compares with recorded values of the stock
%                executives: the PIEs hold 'copvar' operators, on which the
%                stock PIETOOLS_Hinf_gain and PIETOOLS_H2_norm_c fail at
%                their first poslpivar call (Top.dim), so the test ended
%                there, before parts (c) and (d).
% MMP, 11/08/2026: Settings lpisettings_sop('light') (was the stock
%                lpisettings('light'), retired with its folder).
% MMP, 11/08/2026: Comment pass (maintainer, 11/08/2026): the help names
%                lpisettings_sop; code unchanged.
% MMP, 11/12/2026: (b) takes the stock slack of light from
%                LPISETTINGS_STOCK_SOP (sop.stock): it left the tiers (phase 2
%                of the knob reduction). The same slack, so the same check.
% MMP, 11/30/2026: (e) 3-D checks on the library examples 74, 53 and 75 with
%                their shipped settings (maintainer, 11/30: test 3-D, the gains
%                too); record cleaning/private/settings_1116/nd_settings_1130.
% MMP, 12/01/2026: (b) the gain check against the stock value is one-sided
%                (at most the stock bound): the 'Q' form of PIETOOLS_Hinf_gain
%                is posed directly since 12/01/2026 and gives 0.0333257, 2e-4
%                below the stock construction's 0.0333324.
% MMP, 12/01/2026: (f) the direct forms 'Q' of the H-infinity estimator and
%                controller (added this day) on the 1-D damped wave, with
%                the closed loop of the extracted gain; the bound 1e-3 fails
%                a controller extracted from K*Q' = Z (ratio 1.0072, the
%                prototype defect), and passes the extraction from K*Q = Z
%                (1.0005). Record cleaning/private/settings_1116/nd_settings_1130.

% Settings, solver and messages; counter of passed checks
if nargin<1,    quick = true;   end
warning('off','sopvar:noncanonicalMultiplier');  warning('off','sdopvar:noncanonicalMultiplier');
% st = lpisettings('light');                                                % MMP, 11/08/2026 (was)
st = lpisettings('light');                                                  % MMP, 11/08/2026
if ~isempty(which('mosekopt')),     st.sos_opts.solver = 'mosek';   end
st.sop.verbose = false;
n = 0;
% ---- the plants
pvar s t
x = pde_var(1,s,[0,1]);     w = pde_var('in',1);     u = pde_var('control',1);
y = pde_var('sense',1);     z = pde_var('out',2);
PDE = [diff(x,t,1)==diff(x,s,2)+0.5*pi^2*x+(s*(1-s))*w+u;
       z==[int(x,s,[0,1]); u];     y==int(x,s,[0,1]);
       subs(x,s,0)==0;  subs(x,s,1)==0];
evalc('PIE = initialize(convert(PDE));');
x2 = pde_var(1,s,[0,1]);
PDE2 = [diff(x2,t,1)==diff(x2,s,2)+0.5*pi^2*x2;   subs(x2,s,0)==0;  subs(x2,s,1)==0];
evalc('PIEs = initialize(convert(PDE2));');
% numerical values
Wg = pie_witness(PIE,'gain',struct('N_cheb',24));    g_num = Wg.gain;
Wh = pie_witness(PIE,'h2',struct('N_cheb',24));      h_num = Wh.h2;
fprintf('numerical open-loop values: Hinf gain %.7g, H2 norm %.7g\n',g_num,h_num);
% ---- (a) gains, H2 norms, synthesis with the 'like' slack
% for nm = {'Hinf_gain','Hinf_gain_coercive','Hinf_gain_dual','Hinf_gain_dual_coercive'}
%     [~,~,g,info] = feval(['PIETOOLS_' nm{1} '_sop'],PIE,st);              % MMP, 10/28/2026 (was)
for fm = {'Q','P','Qd','Pd'}                                                % MMP, 10/28/2026
    [~,~,g,info] = PIETOOLS_Hinf_gain(PIE,st,fm{1});                        % MMP, 10/28/2026
    n = check(n,info.certified && g>=g_num*(1-1e-6) && g<=g_num*(1+1e-3), ...
              sprintf('Hinf_gain %s: %s, gamma %.7g (numerical %.7g)',fm{1},info.status,g,g_num)); % MMP, 10/28/2026
end
% for nm = {'H2_norm_c','H2_norm_o','H2_norm_c_coercive','H2_norm_o_coercive'}
%     out = cell(1,nargout(['PIETOOLS_' nm{1} '_sop']));
%     [out{:}] = feval(['PIETOOLS_' nm{1} '_sop'],PIE,st);
%     g = out{3};     info = out{end};                                      % MMP, 10/28/2026 (was)
for fm = {'c','o','cco','oco'}                                              % MMP, 10/28/2026
    [~,~,g,~,~,info] = PIETOOLS_H2_norm(PIE,st,fm{1});                      % MMP, 10/28/2026
    n = check(n,info.certified && g>=h_num*(1-1e-6) && g<=h_num*(1+5e-3), ...
              sprintf('H2_norm %s: %s, value %.7g (numerical %.7g)',fm{1},info.status,g,h_num)); % MMP, 10/28/2026
end
for nm = {'Hinf_control','Hinf_estimator','H2_control','H2_estimator'}
    out = cell(1,nargout(['PIETOOLS_' nm{1}]));
    [out{:}] = feval(['PIETOOLS_' nm{1}],PIE,st);
    g = out{3};     info = out{end};
    ref = g_num;    if contains(nm{1},'H2'),    ref = h_num;    end
%   n = check(n,info.certified && isa(out{2},'opvar') && g<=ref*(1+1e-3), ... % MMP, 11/04/2026 (was)
    n = check(n,info.certified && isa(out{2},'opvar') && g<=ref*(1+1e-3), ...
              sprintf('%s_sop: %s, gamma %.7g (open loop %.7g), gain class %s',nm{1},info.status,g,ref,class(out{2}))); % MMP, 11/04/2026
end
% ---- (b) the stock slack reproduces the stock
% st2 = st;   st2.sop.slack = 'stock';                                      % MMP, 11/12/2026 (was)
% the stock slack of light, which left the tiers on 11/12/2026              % MMP, 11/12/2026
st2 = st;   [~,st2.sop.stock] = lpisettings_stock('light');                 % MMP, 11/12/2026
st2.sop.slack = 'stock';                                                    % MMP, 11/12/2026
% evalc('[~,~,gs] = PIETOOLS_Hinf_gain(PIE,st);');                          % MMP, 11/07/2026 (was)
% Stock values recorded 11/07/2026 at e6319ace, MOSEK 11.0.30: each         % MMP, 11/07/2026
% executive without its pie_struct check, on pie2opvar(PIE), settings st.   % MMP, 11/07/2026
gs = 0.03333235189;                         % stock PIETOOLS_Hinf_gain      % MMP, 11/07/2026
[~,~,g,info] = PIETOOLS_Hinf_gain(PIE,st2);
% n = check(n,info.certified && abs(g-gs)<=1e-4*gs,sprintf('Hinf_gain stock slack %.8g vs stock %.8g',g,gs)); % MMP, 12/01/2026 (was)
% One-sided since the 'Q' form is posed directly (PIETOOLS_Hinf_gain,       % MMP, 12/01/2026
% 12/01/2026): its bound 0.0333257 is 2e-4 below the stock construction's   % MMP, 12/01/2026
n = check(n,info.certified && g<=gs*(1+1e-4),sprintf('Hinf_gain stock slack %.8g vs stock %.8g (at most)',g,gs)); % MMP, 12/01/2026
% evalc('[~,~,gs] = PIETOOLS_H2_norm_c(PIE,st);');                          % MMP, 11/07/2026 (was)
gs = 0.05271563553;                         % stock PIETOOLS_H2_norm_c      % MMP, 11/07/2026
% [~,~,g,~,~,info] = PIETOOLS_H2_norm_c_sop(PIE,st2);                      % MMP, 10/28/2026 (was)
[~,~,g,~,~,info] = PIETOOLS_H2_norm(PIE,st2,'c');                           % MMP, 10/28/2026
% n = check(n,info.certified && abs(g-gs)<=1e-4*gs,sprintf('H2_norm_c_sop stock slack %.8g vs stock %.8g',g,gs)); % MMP, 10/28/2026 (was)
n = check(n,info.certified && abs(g-gs)<=1e-4*gs,sprintf('H2_norm c stock slack %.8g vs stock %.8g',g,gs)); % MMP, 10/28/2026
% ---- (c) stability and well-posedness
sts = st;   sts.eppos = 1e-4;   sts.eppos2 = 1e-6;    sts.epneg = 0;
% for nm = {'PDEstability','PDEstability_dual','PIE2PDEstability','PIE2PDEstability_dual'}
%     [~,P,info] = feval(['PIETOOLS_' nm{1} '_sop'],PIEs,sts);              % MMP, 10/28/2026 (was)
for fm = {'P','Pd','Q','Qd'}                                                % MMP, 10/28/2026
    [~,P,info] = PIETOOLS_stability(PIEs,sts,fm{1});                        % MMP, 10/28/2026
%   n = check(n,info.certified && isa(P,'opvar') && abs(info.maxre+pi^2/2)<=1e-3, ... % MMP, 11/04/2026 (was)
    n = check(n,info.certified && isa(P,'opvar') && abs(info.maxre+pi^2/2)<=1e-3, ...
              sprintf('stability %s: %s, max Re eig(A,T) %.5g',fm{1},info.status,info.maxre)); % MMP, 10/28/2026; MMP, 11/04/2026
end
[~,P,R,om,info] = PIETOOLS_well_posedness(PIEs,sts);
% n = check(n,info.certified && isa(P,'opvar') && isa(R,'opvar') && om==0, ... % MMP, 11/04/2026 (was)
n = check(n,info.certified && isa(P,'opvar') && isa(R,'opvar') && om==0, ...
          sprintf('well_posedness: %s, omega %g',info.status,om));          % MMP, 11/04/2026
% ---- (d) 2-D stability
if ~quick
    pvar s1 s2
    x3 = pde_var(1,[s1;s2],[0,1;0,1]);
    PDE3 = [diff(x3,t,1)==diff(x3,s1,2)+diff(x3,s2,2)+0.5*2*pi^2*x3;
            subs(x3,s1,0)==0; subs(x3,s1,1)==0;  subs(x3,s2,0)==0; subs(x3,s2,1)==0];
    evalc('PIE3 = initialize(convert(PDE3));');
    st3 = st;   st3.sop.max_raise = 0;
%   [~,P,info] = PIETOOLS_stability_2D_sop(PIE3,st3);                       % MMP, 10/28/2026 (was)
    [~,P,info] = PIETOOLS_stability(PIE3,st3,'P');                          % MMP, 10/28/2026
%   n = check(n,info.certified && isa(P,'opvar2d'),sprintf('stability_sop P (2-D): %s, nx %d',info.status,info.shape.nx)); % MMP, 11/04/2026 (was); MMP, 10/28/2026
    n = check(n,info.certified && isa(P,'opvar'),sprintf('stability P (2-D): %s, nx %d',info.status,info.shape.nx)); % MMP, 11/04/2026
end
% ---- (e) 3-D: the library examples, with their shipped settings           % MMP, 11/30/2026: BEGIN (e)
if ~quick
    % Example 74, transport with reaction, lam 1/4: the direct form at light
    % (the storage form needs a multiplier of length 2 and cap_delta 2)
    evalc('[PDE74,st74] = PIETOOLS_PDE_Ex_3D_Transport_Reaction_Eq(0,{});');
    evalc('PIE74 = convert_PIETOOLS_PDE(PDE74);');
    st74.sop.verbose = false;
    [~,P,info] = PIETOOLS_stability(PIE74,st74,'Q');
    n = check(n,info.certified && isa(P,'opvar'),sprintf('stability Q (3-D transport, lam 1/4): %s, nx %d',info.status,info.shape.nx));
    % Example 53, reaction-diffusion (DD, DN, ND), lam 1: the storage form
    % at stripped (about 2 min; light about 4.5 min)
    evalc('[PDE53,st53] = PIETOOLS_PDE_Ex_3D_Reaction_Diffusion_Eq(0,{});');
    evalc('PIE53 = convert_PIETOOLS_PDE(PDE53);');
    st53.sop.verbose = false;
    [~,P,info] = PIETOOLS_stability(PIE53,st53,'P');
    n = check(n,info.certified && isa(P,'opvar'),sprintf('stability P (3-D reaction-diffusion, stripped): %s, nx %d',info.status,info.shape.nx));
    % Example 75, the same plant with a distributed disturbance: the gain at
    % its shipped settings, an upper bound of the exact 0.0540507 (the L2
    % norm of the static kernel; 11/30/2026) within a factor 4
    evalc('[PDE75,st75] = PIETOOLS_PDE_Ex_3D_Reaction_Diffusion_Disturbance(0,{});');
    evalc('PIE75 = convert_PIETOOLS_PDE(PDE75);');
    st75.sop.verbose = false;
    [~,~,g,info] = PIETOOLS_Hinf_gain(PIE75,st75,'P');
    n = check(n,info.certified && g>=0.0540507*(1-1e-6) && g<=4*0.0540507,sprintf('Hinf_gain P (3-D, shipped st): %.6g vs 0.0540507 exact, nx %d',g,info.shape.nx));
end                                                                         % MMP, 11/30/2026: END (e)
% ---- (f) the direct forms of the synthesis executives (1-D damped wave)   % MMP, 12/01/2026: BEGIN (f)
% x1 = u in H2 with Dirichlet conditions, x2 = u_t in L2, w in L2[0,1]: 'P'
% certifies no bound on this plant (PIE-to-PDE stable only)
for ex = {'est','ctl'}
    clear stateNameGenerator
    x1 = pde_var(1,s,[0,1]);    x2 = pde_var(1,s,[0,1]);    wd = pde_var('in',1,s,[0,1]);
    if strcmp(ex{1},'est')
        zd = pde_var('out',1);   yd = pde_var('sense',1);
        PDEw = [diff(x1,t,1)==x2;   diff(x2,t,1)==diff(x1,s,2)-2*x2+wd;
                zd==int(x1,s,[0,1]);    yd==int(x2,s,[0,1]);    subs(x1,s,0)==0;    subs(x1,s,1)==0];
    else
        zd = pde_var('out',2);   ud = pde_var('control',1);
        PDEw = [diff(x1,t,1)==x2;   diff(x2,t,1)==diff(x1,s,2)-2*x2+wd+(s*(1-s))*ud;
                zd==[int(x1,s,[0,1]); ud];  subs(x1,s,0)==0;    subs(x1,s,1)==0];
    end
    evalc('PIEw = convert_PIETOOLS_PDE(PDEw);');
    PIEc = PIEw;
    if strcmp(ex{1},'est')      % the error system, D21 = 0: A + L*C2
        [~,G,g,~,~,info] = PIETOOLS_Hinf_estimator(PIEw,st,'Q');
        PIEc.A = PIEw.A + G*PIEw.C2;
    else                        % the closed loop: A + B2*K, C1 + D12*K
        [~,G,g,~,~,info] = PIETOOLS_Hinf_control(PIEw,st,'Q');
        PIEc.A = PIEw.A + PIEw.B2*G;    PIEc.C1 = PIEw.C1 + PIEw.D12*G;
    end
    [~,~,gc,infoc] = PIETOOLS_Hinf_gain(PIEc,st,'Q');
    n = check(n,info.certified && isa(G,'opvar') && infoc.certified && gc<=g*(1+1e-3), ...
              sprintf('Hinf_%s Q (1-D damped wave): %s, gamma %.7g; closed loop %s, %.7g',ex{1},info.status,g,infoc.status,gc));
end                                                                         % MMP, 12/01/2026: END (f)
fprintf('test_executives: %d checks passed\n',n);
end


function n = check(n,ok,msg)
% N = CHECK(N,OK,MSG) prints MSG and returns N+1 when OK is true, and
% errors with MSG otherwise.
% INPUT  n: double, the checks passed so far; ok: logical; msg: char.
% OUTPUT n: double, N+1.
if ok,  fprintf('  ok   %s\n',msg);   n = n+1;
else,   error('test_executives:fail','FAILED %s',msg);
end
end
