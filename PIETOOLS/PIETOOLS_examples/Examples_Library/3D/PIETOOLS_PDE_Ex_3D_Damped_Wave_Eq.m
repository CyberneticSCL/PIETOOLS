function [PDE_t,st] = PIETOOLS_PDE_Ex_3D_Damped_Wave_Eq(GUI,params)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%% PIETOOLS PDE Examples
% [PDE_t,ST] = PIETOOLS_PDE_EX_3D_DAMPED_WAVE_EQ(GUI,PARAMS) returns the
% 3-D damped wave equation below, as a first-order system in the
% displacement x1 and the velocity x2 (both twice differentiable, as in
% the 2-D damped wave example), with a distributed disturbance w, the
% integral output z, and x = 0 at s_j = 0 and x_{s_j} = 0 at s_j = 1 in
% every direction, as a 'pde_struct' object, and the recommended settings
% ST of its tests. It sets stability = 1, stability_form = 'Q' and
% Hinf_gain = 0 in the base workspace; a nonzero GUI prints that no GUI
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
% % 3D damped wave equation, first-order form:
% % PDE         x1_{t}  = x2
% %             x2_{t}  = c^2*(x1_{s1s1} + x1_{s2s2} + x1_{s3s3}) - 2*a*x2 + w
% % OUT         z       = int_{[0,1]^3} x1 ds
% % With BCs    x1 = x2 = 0 at s_j = 0,  x1_{s_j} = x2_{s_j} = 0 at s_j = 1,
% %             j = 1, 2, 3   (dirichlet = 1: x1 = x2 = 0 on every face).
% %
% % Parameters c (wave speed), a (damping) and dirichlet can be set.
% %
% % The wave is PIE-to-PDE stable, not PIE stable: no storage coercive on
% % the fundamental state decays, so the stability test runs in the
% % direct form (stability_form 'Q'). The gain test is off: the 'Q' form of
% % PIETOOLS_Hinf_gain builds its storage R from the storage row and imposes
% % T'*Q = R, and on this plant it returns unknown in two and three variables
% % (it certifies the twin in one variable); a Q posed directly, as in
% % PIETOOLS_stability, certifies the two-variable twin and is not in the
% % gain executive.
% %
% % Modes (dirichlet = 0): products sin((k1-1/2)*pi*s1) sin((k2-1/2)*pi*s2)
% % sin((k3-1/2)*pi*s3), kj >= 1, with Laplacian eigenvalue mu_k =
% % pi^2*((k1-1/2)^2 + (k2-1/2)^2 + (k3-1/2)^2) >= 3*pi^2/4; each mode obeys
% % q'' + 2*a*q' + c^2*mu_k*q = 0, so for a^2 < 3*pi^2*c^2/4 every mode is
% % underdamped and the decay rate is exactly a; the system is
% % exponentially stable if and only if a > 0.
% % Transfer operator from w in L2 to z: norm(G(i*om)) = sqrt(sum_k phat_k^2 /
% % abs(c^2*mu_k - om^2 + 2*a*i*om)^2), phat_k^2 = prod_j 2/((kj-1/2)^2*pi^2).
% % For a = 1, c = 1 the H-infinity norm is the resonance peak at om = 2.328,
% % 0.145568 (static gain 0.0999485); for a = 2, c = 1 the peak is at om = 0
% % and the norm is the static gain 0.0999485.
% % Modes (dirichlet = 1): products of sin(kj*pi*sj), mu_k = pi^2*(k1^2 +
% % k2^2 + k3^2) >= 3*pi^2, phat_k^2 = prod_j 8/(kj^2*pi^2) over odd kj;
% % for a = c = 1 the H-infinity norm is 0.0684307 at om = 5.255 (static
% % gain 0.0249871), for a = 2, c = 1 it is 0.0363921 at om = 4.6565.
% % (Modal series, 20 modes per direction, 11/30-12/01/2026.)
% %---------------------------------------------------------------------% %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - PIETOOLS_PDE_Ex_3D_Damped_Wave_Eq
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
% Initial coding MMP - 11/30/2026

% Initialize variables
pvar s1 s2 s3

%%% Executive Function:
evalin('base','stability = 1;');
evalin('base','stability_form = ''Q'';');   % the direct form: the wave is PIE-to-PDE stable, not PIE stable
evalin('base','Hinf_gain = 0;');            % the 'Q' gain form returns unknown on this plant in 2 and 3 variables (header)

% Default parameters, overridden by the assignment strings in params
c = 1;  a = 1;  dirichlet = 0;   % dirichlet = 1: x1 = x2 = 0 on every face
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
dom = [0,1;0,1;0,1];
x1 = pde_var([s1;s2;s3],dom,[2;2;2]);
x2 = pde_var([s1;s2;s3],dom,[2;2;2]);   % the velocity, twice differentiable like x1
w = pde_var('in',1,[s1;s2;s3],dom);
z = pde_var('out',1);
PDE_t = [diff(x1,'t')==x2;
         diff(x2,'t')==c^2*(diff(x1,s1,2)+diff(x1,s2,2)+diff(x1,s3,2)) - 2*a*x2 + w;
         z==int(x1,[s1;s2;s3],dom)];
x = [x1;x2];
if dirichlet
    PDE_t = [PDE_t;
             subs(x,s1,0)==0;   subs(x,s1,1)==0;
             subs(x,s2,0)==0;   subs(x,s2,1)==0;
             subs(x,s3,0)==0;   subs(x,s3,1)==0];
else
    PDE_t = [PDE_t;
             subs(x,s1,0)==0;   subs(diff(x,s1),s1,1)==0;
             subs(x,s2,0)==0;   subs(diff(x,s2),s2,1)==0;
             subs(x,s3,0)==0;   subs(diff(x,s3),s3,1)==0];
end


% Example-specific settings: the light tier with the face terms of the
% slack one weight degree below the plain term (the set of the 2-D entry)
% and the lift at its least degree; the 3-D term set of the tier (seven
% equal blocks) gives a program an order of magnitude larger. The
% stability LPI needs a compute node with more than 64 GB of memory; it
% does not fit a workstation.
st = lpisettings('light');
st.lpi.ineq.psatz{3} = 'faces1';
st.lpi.ineq.dD = [1 1 0];

% No GUI representation of this system
if GUI~=0
    disp('No GUI representation available for this system.')
end

end
