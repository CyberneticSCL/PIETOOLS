function [PDE_t,st] = PIETOOLS_PDE_Ex_2D_Wave_Eq_Disturbance(GUI,params)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%% PIETOOLS PDE Examples
% [PDE_t,ST] = PIETOOLS_PDE_EX_2D_WAVE_EQ_DISTURBANCE(GUI,PARAMS) returns
% the 2-D damped wave equation below, as a first-order system in the
% displacement x1 and the velocity x2, with a distributed disturbance w,
% the integral output z and Dirichlet BCs on every edge, as a 'pde_struct'
% object, and the recommended settings ST of its tests. It sets
% stability = 1, stability_form = 'Q', Hinf_gain = 1 and Hinf_gain_form =
% 'Q' in the base workspace; a nonzero GUI prints that no GUI
% representation exists.
%
% INPUT
% - GUI:        Binary index {0,1} indicating whether or not a GUI
%               implementation of the example should be produced.
% - params:     Optional parameters for the example, that should be
%               specified as a cell of strings e.g. {'a=2;','c=1;'}.
%
% OUTPUT
% - PDE_t:      PDE structure defining the example system in the term-based
%               format.
% - st:         recommended settings (lpisettings structure) for the tests
%               this file names.
%
% %---------------------------------------------------------------------% %
% % 2D damped wave equation, first-order form:
% % PDE         x1_{t}  = x2
% %             x2_{t}  = c^2*(x1_{s1s1} + x1_{s2s2}) - 2*a*x2 + w
% % OUT         z       = int_{[0,1]^2} x1 ds
% % With BCs    x1 = 0 on every edge of [0,1]^2.
% %
% % Parameters c (wave speed) and a (damping) can be set.
% %
% % The wave is PIE-to-PDE stable, not PIE stable (M. M. Peet,
% % Hierarchical Stability and Lyapunov Conditions for Linear PDEs,
% % arXiv:2603.17536, 2026, Example 1: the undamped wave in this state,
% % x1 the displacement and x2 the velocity, with the generalized storage
% % T'*Q): no storage coercive on the fundamental state decays, so both
% % tests run in the direct form. The 2-D damped wave in the state
% % [phi; phi_t] is Sec. 7.2.2 of D. Jagt and M. M. Peet (2025), the file
% % PIETOOLS_PDE_Ex_2D_Wave_Eq_Damped.
% %
% % Modes: products sin(k1*pi*s1) sin(k2*pi*s2) with Laplacian eigenvalue
% % mu_k = pi^2*(k1^2 + k2^2) >= 2*pi^2; each mode obeys q'' + 2*a*q' +
% % c^2*mu_k*q = 0, so for a^2 < 2*pi^2*c^2 every mode is underdamped and
% % the decay rate is exactly a; the system is exponentially stable if and
% % only if a > 0.
% % Transfer operator from w in L2 to z: norm(G(i*om)) = sqrt(sum_k phat_k^2 /
% % abs(c^2*mu_k - om^2 + 2*a*i*om)^2), phat_k^2 = prod_j 8/(kj^2*pi^2) over odd
% % kj (even modes integrate to zero). For a = 1, c = 1 the H-infinity
% % norm is the resonance peak at om = 4.212, 0.0937489 (static gain
% % 0.0412615). (Modal series, 21 odd modes per direction, 12/01/2026.)
% %---------------------------------------------------------------------% %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - PIETOOLS_PDE_Ex_2D_Wave_Eq_Disturbance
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
evalin('base','stability_form = ''Q'';');   % the direct form: the wave is PIE-to-PDE stable, not PIE stable
evalin('base','Hinf_gain = 1;');
evalin('base','Hinf_gain_form = ''Q'';');   % the direct form of the gain test

% Default parameters, overridden by the assignment strings in params
c = 1;  a = 1;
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
x1 = pde_var([s1;s2],dom,[2;2]);    % the displacement, twice differentiable
x2 = pde_var([s1;s2],dom);          % the velocity, in L2
w = pde_var('in',1,[s1;s2],dom);
z = pde_var('out',1);
PDE_t = [diff(x1,'t')==x2;
         diff(x2,'t')==c^2*(diff(x1,s1,2)+diff(x1,s2,2)) - 2*a*x2 + w;
         z==int(x1,[s1;s2],dom);
         subs(x1,s1,0)==0;   subs(x1,s1,1)==0;
         subs(x1,s2,0)==0;   subs(x1,s2,1)==0];


% Example-specific settings: the light tier, whose 2-D entry (face terms
% one weight degree below the plain term, no cap on the slack) certifies
% both tests on the workstation. The gain needs that lift: without the
% face terms and with the lift at its least degree it returns unknown.
st = lpisettings('light');

% No GUI representation of this system
if GUI~=0
    disp('No GUI representation available for this system.')
end

end
