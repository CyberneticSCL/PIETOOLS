function [PDE_t,st] = PIETOOLS_PDE_Ex_2D_Plate_Eq_with_Controlled_Input(GUI,params)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%% PIETOOLS PDE Examples
% [PDE_t,ST] = PIETOOLS_PDE_EX_2D_PLATE_EQ_WITH_CONTROLLED_INPUT(GUI,PARAMS)
% returns the hinged Kirchhoff plate with viscous damping below, in the
% moment-velocity form of PIETOOLS_PDE_Ex_2D_Plate_Eq_Hinged (v = Lap x
% and x2 = x_t, both twice differentiable in each variable), with a
% disturbance w(t) and a control u(t) that enter through the weight
% b(s) = s1*(1-s1)*s2*(1-s2), and the regulated output z = [int x2; r*u],
% as a 'pde_struct' object, and the settings ST of its H-infinity optimal
% controller synthesis. It sets Hinf_control = 1 in the base workspace; a
% nonzero GUI prints that no GUI representation exists.
%
% INPUT
% - GUI:        Binary index {0,1} indicating whether or not a GUI
%               implementation of the example should be produced.
% - params:     Optional parameters for the example, that should be
%               specified as a cell of strings e.g. {'a=2;','r=0.1;'}.
%
% OUTPUT
% - PDE_t:      PDE structure defining the example system in the term-based
%               format.
% - st:         recommended settings (lpisettings structure) for the test
%               this file names.
%
% %---------------------------------------------------------------------% %
% % Hinged Kirchhoff plate with viscous damping and a distributed actuator,
% % x_{tt} = -Lap^2 x - 2*a*x_{t} + b(s)*(w(t) + u(t)) with x = Lap x = 0 on
% % the edges of [0,1]^2, in the moment-velocity form v = Lap x, x2 = x_{t}:
% % PDE         v_{t}  = x2_{s1s1} + x2_{s2s2}
% %             x2_{t} = -(v_{s1s1} + v_{s2s2}) - 2*a*x2 + b(s)*(w(t) + u(t)),
% %             b(s) = s1*(1-s1)*s2*(1-s2)
% % OUT         z      = [int_{[0,1]^2} x2 ds;  r*u]
% % With BCs    v = 0 and x2 = 0 at s1 = 0, s1 = 1, s2 = 0 and s2 = 1.
% %
% % Parameters a (the damping, > 0) and r (the weight of the control
% % effort, > 0) can be set.
% %
% % The plant is that of PIETOOLS_PDE_Ex_2D_Plate_Eq_Hinged (the damped
% % hinged plate of Loyola (2025), arXiv:2511.17468, Eq. (1.1.2) and
% % Sec. 2.1, with constant damping, on the square; its modes and the
% % reduction to v, x2 are given there), with the weight b, one sixteenth
% % of the weight of that file, and an actuator of the shape b of the
% % disturbance, as in the 1-D
% % PIETOOLS_PDE_Ex_Reaction_Diffusion_Eq_with_Controlled_Input: the
% % controller LPI is infeasible for a disturbance in L2 that enters the
% % PDE directly (measured in one variable), so the disturbance enters
% % through b, which vanishes on the boundary. The controller LPI is the
% % dual LPI of Shivakumar, Das, Weiland and Peet (2020), Duality and
% % H-infinity-optimal control of coupled ODE-PDE systems, Proc. IEEE
% % Conf. Decision and Control, pp. 5689-5696 (P >= eppos I, Z = K*P),
% % here in two variables. In this state the plate energy is the squared
% % L2 norm of the PDE state, a storage of that form.
% % The regulated output is the velocity, not the moment of example 77: on
% % z = [int v; u] the controller LPI returns unknown at the light tier,
% % before and after the raise of the slack weight.
% %
% % Limit of control: w and u enter through the same b, so int x2 =
% % G*(w + u) for every controller, with G the open-loop transfer function
% % below. At each om the closed-loop transfer function T from w to z then
% % satisfies |T(i*om)|^2 >= min_t (|G|^2*|1 + t|^2 + r^2*|t|^2) =
% % r^2*|G|^2/(r^2 + |G|^2), so no controller brings the H-infinity norm
% % below r*|G|/sqrt(r^2 + |G|^2) at the peak of |G|. For r = 1 that bound
% % is within 0.01 % of the open-loop norm: control of unit weight cannot
% % improve on u = 0 (the LPI then certifies a bound above the open loop,
% % after the raise of the slack weight). The default r = 0.01 leaves the
% % interval between that bound and the open-loop norm to the controller,
% % and the LPI certifies a bound in it at the first pass.
% %
% % Open loop (u = 0): the transfer function from w(t) to int x2 is
% % G(i*om) = sum_k phat_k*bhat_k*i*om/(lam_k - om^2 + 2*a*i*om) over odd
% % k1, k2, with mu_k = pi^2*(k1^2 + k2^2), lam_k = mu_k^2, phat_k =
% % 8/(k1*k2*pi^2) and bhat_k = 32/(k1^3*k2^3*pi^6); for a = 1 its
% % H-infinity norm is the resonance peak 0.0134900 at om = 19.739 (static
% % gain 0); the lower bound above on the closed loop is 0.00803 for
% % r = 0.01 and 0.0134888 for r = 1. (Modal series, 20 odd modes per
% % direction, 12/01/2026.)
% %---------------------------------------------------------------------% %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - PIETOOLS_PDE_Ex_2D_Plate_Eq_with_Controlled_Input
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
% If you modify this code, document all changes carefully and include date
% authorship, and a brief description of modifications
% For support, contact M. Peet, Arizona State University at mpeet@asu.edu
% Initial coding MMP - 12/01/2026

% Initialize variables
pvar s1 s2

%%% Executive Function:
evalin('base','Hinf_control = 1;');

% Default parameters, overridden by the assignment strings in params
a = 1;  r = 0.01;   % r: the weight of the control effort in z
npars = length(params);
if npars~=0
    %%% Specify potential parameters
    for j=1:npars
        eval(params{j});
    end
end


% % % Construct the PDE.
%%% pde_var input
clear stateNameGenerator
dom = [0,1;0,1];
v = pde_var([s1;s2],dom,[2;2]);         % the moment Lap x, twice differentiable in s1 and in s2
x2 = pde_var([s1;s2],dom,[2;2]);        % the velocity x_t, twice differentiable in s1 and in s2
w = pde_var('in',1);
u = pde_var('control',1);
z = pde_var('out',2);
b = s1*(1-s1)*s2*(1-s2);                % the shape of the disturbance and of the actuator: zero on the boundary
PDE_t = [diff(v,'t')==diff(x2,s1,2)+diff(x2,s2,2);
         diff(x2,'t')==-(diff(v,s1,2)+diff(v,s2,2)) - 2*a*x2 + b*w + b*u;
         z==[int(x2,[s1;s2],dom); r*u];
         subs([v;x2],s1,0)==0;   subs([v;x2],s1,1)==0;
         subs([v;x2],s2,0)==0;   subs([v;x2],s2,1)==0];


% Example-specific settings: the light tier (its first pass certifies for
% r = 0.01).
st = lpisettings('light');

% No GUI representation of this system
if GUI~=0
    disp('No GUI representation available for this system.')
end

end
