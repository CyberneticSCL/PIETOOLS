function [PDE_t,st] = PIETOOLS_PDE_Ex_2D_Plate_Eq_with_Observed_Output(GUI,params)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%% PIETOOLS PDE Examples
% [PDE_t,ST] = PIETOOLS_PDE_EX_2D_PLATE_EQ_WITH_OBSERVED_OUTPUT(GUI,PARAMS)
% returns the hinged Kirchhoff plate with viscous damping below, in the
% moment-velocity form of PIETOOLS_PDE_Ex_2D_Plate_Eq_Hinged (v = Lap x
% and x2 = x_t, both twice differentiable in each variable), with the
% disturbance w(t) through the weight b(s) = s1*(1-s1)*s2*(1-s2), the
% regulated output z, the mean velocity, and the sensed output y, the
% b-weighted mean velocity, as a 'pde_struct' object, and the recommended
% settings ST of its H-infinity optimal estimator synthesis. It sets
% Hinf_estimator = 1 in the base workspace; a nonzero GUI prints that no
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
% - st:         recommended settings (lpisettings structure) for the test
%               this file names.
%
% %---------------------------------------------------------------------% %
% % Hinged Kirchhoff plate with viscous damping, x_{tt} = -Lap^2 x -
% % 2*a*x_{t} + b(s)*w(t) with x = Lap x = 0 on the edges of [0,1]^2, in
% % the moment-velocity form v = Lap x, x2 = x_{t}:
% % PDE         v_{t}  = x2_{s1s1} + x2_{s2s2}
% %             x2_{t} = -(v_{s1s1} + v_{s2s2}) - 2*a*x2 + b(s)*w(t),
% %             b(s) = s1*(1-s1)*s2*(1-s2)
% % OUT         z      = int_{[0,1]^2} x2 ds
% % SENSE       y      = int_{[0,1]^2} 36*b(s)*x2 ds
% % With BCs    v = 0 and x2 = 0 at s1 = 0, s1 = 1, s2 = 0 and s2 = 1.
% % The sensor weight 36*b has integral 1: y is a weighted mean velocity
% % (a shaped distributed sensor), z the mean velocity.
% %
% % Parameter a (the damping, > 0) can be set.
% %
% % The plant is that of PIETOOLS_PDE_Ex_2D_Plate_Eq_Hinged (the damped
% % hinged plate of Loyola (2025), arXiv:2511.17468, Eq. (1.1.2) and
% % Sec. 2.1, with constant damping, on the square; its modes and the
% % reduction to v, x2 are given there), with the weight b, one sixteenth
% % of the weight of that file, and with the velocity as the regulated and
% % the sensed quantity. In this state the plate energy is the squared
% % L2 norm of the PDE state, and the estimator LPI is posed on a storage
% % P >= eppos I of that state: the LPI of Das, Shivakumar, Weiland and
% % Peet (2019), H-infinity optimal estimation for linear coupled PDE
% % systems, Proc. IEEE Conf. Decision and Control, pp. 262-267 (Z = P*L),
% % here in two variables.
% % The regulated output is the velocity, not the moment of example 77: on
% % z = int v the gain LPI in that storage form returns unknown at the
% % first pass of the light tier, and the estimator LPI returns unknown
% % before and after the raise of the slack weight. The sensed output
% % differs from z: with y = z + noise the estimate z_hat = y bounds the
% % error by the noise gain, and with y = z the error is zero, so neither
% % tests the estimator.
% % At the light tier the estimator LPI returns unknown at the first pass
% % and certifies after the raise of the slack weight that the tier
% % allows, with a bound below the open-loop gain and above the error of
% % the static estimate below. With y = int v, the mean moment, it
% % certifies a bound above the open-loop gain; with the weight 16*b it
% % returns unknown after the raise.
% %
% % References (modal series, 20 odd modes per direction, 12/01/2026): the
% % transfer functions from w to z and to y are G_z(i*om) = sum_k
% % phat_k*bhat_k*i*om/(lam_k - om^2 + 2*a*i*om) and G_y, the same with
% % phat_k replaced by 36*bhat_k, over odd k1, k2, with mu_k =
% % pi^2*(k1^2 + k2^2), lam_k = mu_k^2, phat_k = 8/(k1*k2*pi^2) and bhat_k
% % = 32/(k1^3*k2^3*pi^6). For a = 1 the open-loop gain (L = 0) is the
% % H-infinity norm of G_z, 0.0134900 at om = 19.739; the static estimate
% % z_hat = c*y gives the error norm min_c ||G_z - c*G_y||, 0.000295 at
% % c = 0.69 (the modes beyond the first, which y and z weight
% % differently).
% %---------------------------------------------------------------------% %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - PIETOOLS_PDE_Ex_2D_Plate_Eq_with_Observed_Output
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
evalin('base','Hinf_estimator = 1;');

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
y = pde_var('sense',1);
b = s1*(1-s1)*s2*(1-s2);                % the shape of the disturbance: zero on the boundary
PDE_t = [diff(v,'t')==diff(x2,s1,2)+diff(x2,s2,2);
         diff(x2,'t')==-(diff(v,s1,2)+diff(v,s2,2)) - 2*a*x2 + b*w;
         z==int(x2,[s1;s2],dom);
         y==int(36*b*x2,[s1;s2],dom);
         subs([v;x2],s1,0)==0;   subs([v;x2],s1,1)==0;
         subs([v;x2],s2,0)==0;   subs([v;x2],s2,1)==0];


% Example-specific settings: the light tier. Its first pass returns
% unknown; the raise of the slack weight that the tier allows certifies.
st = lpisettings('light');

% No GUI representation of this system
if GUI~=0
    disp('No GUI representation available for this system.')
end

end
