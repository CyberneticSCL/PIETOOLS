function [PDE_t,st] = PIETOOLS_PDE_Ex_2D_Plate_Eq_Hinged(GUI,params)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%% PIETOOLS PDE Examples
% [PDE_t,ST] = PIETOOLS_PDE_EX_2D_PLATE_EQ_HINGED(GUI,PARAMS) returns the
% hinged Kirchhoff plate with viscous damping below, as a first-order
% system in the moment v = Lap x and the velocity x2 = x_t (both twice
% differentiable in each variable), with a disturbance w(t) that enters
% through the weight b(s) = 16*s1*(1-s1)*s2*(1-s2) and the integral output
% z, as a 'pde_struct' object, and the recommended settings ST of its tests.
% It sets stability = 1, stability_form = 'Q', Hinf_gain = 1 and
% Hinf_gain_form = 'Q' in the base workspace; a nonzero GUI prints that no
% GUI representation exists.
%
% INPUT
% - GUI:        Binary index {0,1} indicating whether or not a GUI
%               implementation of the example should be produced.
% - params:     Optional parameters for the example, that should be
%               specified as a cell of strings e.g. {'a=2;'}.
%
% OUTPUT
% - PDE_t:      PDE structure defining the example system in the term-based
%               format.
% - st:         recommended settings (lpisettings structure) for the tests
%               this file names.
%
% %---------------------------------------------------------------------% %
% % Hinged Kirchhoff plate with viscous damping,
% %             x_{tt} = -(x_{s1s1s1s1} + 2*x_{s1s1s2s2} + x_{s2s2s2s2})
% %                      - 2*a*x_{t} + b(s)*w(t),
% %             b(s) = 16*s1*(1-s1)*s2*(1-s2),
% %             x = 0 and x_{s1s1} = 0 at s1 = 0 and s1 = 1,
% %             x = 0 and x_{s2s2} = 0 at s2 = 0 and s2 = 1,
% %             (s1,s2) in [0,1]^2,
% % in the moment-velocity form v = x_{s1s1} + x_{s2s2}, x2 = x_{t}:
% % PDE         v_{t}  = x2_{s1s1} + x2_{s2s2}
% %             x2_{t} = -(v_{s1s1} + v_{s2s2}) - 2*a*x2 + b(s)*w(t)
% % OUT         z      = int_{[0,1]^2} v ds
% % With BCs    v = 0 and x2 = 0 at s1 = 0, s1 = 1, s2 = 0 and s2 = 1.
% % On an edge, x = 0 makes the tangential second derivative vanish, so the
% % hinged conditions are x = Lap x = 0: v and x2 = x_{t} vanish on the
% % boundary. The deflection x = Lap^{-1} v (Dirichlet) is not a PI
% % operator on v, so the output is a functional of v: z = int Lap x is the
% % boundary integral of the normal derivative of x.
% %
% % Parameter a (the damping, > 0) can be set.
% %
% % The model is the damped hinged plate of Loyola (2025), arXiv:2511.17468,
% % Eq. (1.1.2) and Sec. 2.1, x_{tt} + Lap^2 x + a(s)*x_{t} = 0 with
% % x = Lap x = 0 on the boundary, here with the constant damping 2*a, on
% % the square, and with a disturbance. The Kirchhoff model and its hinged
% % and clamped conditions are Lagnese (1989), Boundary Stabilization of
% % Thin Plates, SIAM Studies in Applied Mathematics 10, Ch. 2. The
% % clamped plate with structural damping is PIETOOLS_PDE_Ex_2D_Plate_Eq.
% %
% % In this state the plate energy int (Lap x)^2 + x_{t}^2 ds is the
% % squared L2 norm of the PDE state (v, x2), and for w = 0 its derivative
% % is -4*a*||x2||^2, by the Green identity with v = x2 = 0 on the
% % boundary. A storage <T x, P T x> with P >= eppos I therefore exists
% % (P = I), the form of the storage of the estimator and controller LPIs,
% % which PIETOOLS_PDE_Ex_2D_Plate_Eq_with_Observed_Output and
% % PIETOOLS_PDE_Ex_2D_Plate_Eq_with_Controlled_Input pose on this plate.
% % The tests of this file run in the direct form (stability_form and
% % Hinf_gain_form 'Q'), the form of the plate examples, which contains
% % that storage (Q = P*T): on the output z = int v the gain LPI in the
% % storage forms 'P' and 'Pd' returns unknown at the first pass of
% % the light tier.
% % The disturbance enters through b, which vanishes on the boundary: on
% % a distributed disturbance w(t,s) in L2 the gain LPI of this plate
% % returns unknown at the light tier, with and without the lift raise,
% % the face terms of the slack and its cap; on the disturbance with the
% % shape b it certifies.
% %
% % Modes: sin(k1*pi*s1) sin(k2*pi*s2), kj >= 1, with Laplacian eigenvalue
% % -mu_k, mu_k = pi^2*(k1^2 + k2^2), and Lap^2 eigenvalue lam_k = mu_k^2
% % >= 4*pi^4; each mode obeys q'' + 2*a*q' + lam_k*q = f_k, so for a^2 <
% % 4*pi^4 every mode is underdamped and the decay rate is exactly a; the
% % system is exponentially stable if and only if a > 0.
% % Transfer function from w(t) to z = int v (v_k = -mu_k*q_k):
% % G(i*om) = -sum_k phat_k*bhat_k*mu_k/(lam_k - om^2 + 2*a*i*om) over odd
% % k1, k2, with phat_k = 8/(k1*k2*pi^2) and bhat_k = 512/(k1^3*k2^3*pi^6)
% % (the even modes are orthogonal to 1 and to b). For a = 1 the
% % H-infinity norm is the resonance peak of the first mode, 0.216124 at
% % om = 19.688 (0.108491 at om = 19.533 for a = 2); the static gain is
% % 0.0219839 for every a. (Modal series, 20 odd modes per direction,
% % 12/01/2026.)
% %---------------------------------------------------------------------% %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - PIETOOLS_PDE_Ex_2D_Plate_Eq_Hinged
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
evalin('base','stability = 1;');
evalin('base','stability_form = ''Q'';');   % the direct form of the plate examples (header)
evalin('base','Hinf_gain = 1;');
evalin('base','Hinf_gain_form = ''Q'';');   % the direct form of the gain test

% Default parameter, overridden by the assignment strings in params
a = 1;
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
z = pde_var('out',1);
b = 16*s1*(1-s1)*s2*(1-s2);             % the shape of the disturbance: zero on the boundary, 1 at the center
PDE_t = [diff(v,'t')==diff(x2,s1,2)+diff(x2,s2,2);
         diff(x2,'t')==-(diff(v,s1,2)+diff(v,s2,2)) - 2*a*x2 + b*w;
         z==int(v,[s1;s2],dom);
         subs([v;x2],s1,0)==0;   subs([v;x2],s1,1)==0;
         subs([v;x2],s2,0)==0;   subs([v;x2],s2,1)==0];


% Example-specific settings: the light tier with Q of degree 0 in the
% multiplier and 1 in the integral kernels (the energy storage is
% ||T x||^2, Q = T, and the kernels of T are the piecewise-linear Green
% functions of the second derivative) and the slack lift at its least
% degree (the lift raise enlarges the program and leaves the distributed
% disturbance unknown).
st = lpisettings('light');
st.sop.deg_Q{2} = [0 1 1];
st.lpi.ineq.dD = 0;

% No GUI representation of this system
if GUI~=0
    disp('No GUI representation available for this system.')
end

end
