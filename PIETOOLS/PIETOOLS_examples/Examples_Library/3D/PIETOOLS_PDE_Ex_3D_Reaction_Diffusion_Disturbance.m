function [PDE_t,st] = PIETOOLS_PDE_Ex_3D_Reaction_Diffusion_Disturbance(GUI,params)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%% PIETOOLS PDE Examples
% [PDE_t,ST] = PIETOOLS_PDE_EX_3D_REACTION_DIFFUSION_DISTURBANCE(GUI,PARAMS)
% returns the 3-D reaction-diffusion equation of example 53 with a
% distributed disturbance w, the integral output z, the sensed integral
% output y, and Dirichlet and Neumann BCs, as a 'pde_struct' object, and
% the recommended settings ST of its test. It sets Hinf_gain = 1 and
% Hinf_gain_form = 'P' in the base workspace; a nonzero GUI prints that
% no GUI representation exists.
%
% INPUT
% - GUI:        Binary index {0,1} indicating whether or not a GUI
%               implementation of the example should be produced.
% - params:     Optional parameters for the example, that should be
%               specified as a cell of strings e.g. {'lam=1;','C=1;'}.
%
% OUTPUT
% - PDE_t:      PDE structure defining the example system in the term-based
%               format.
% - st:         recommended settings (lpisettings structure) for the test
%               this file names.
%
% %---------------------------------------------------------------------% %
% % 3D reaction-diffusion equation with disturbance:
% % PDE         x_{t}   = C*(x_{s1s1} + x_{s2s2} + x_{s3s3}) + lam*x + w
% % OUT         z       = int_{[0,1]^3} x ds
% % SENSE       y       = int_{[0,1]^3} x ds
% % With BCs    x(s1=0) = 0;        x(s1=1) = 0;
% %             x(s2=0) = 0;        x_{s2}(s2=1) = 0;
% %             x_{s3}(s3=0) = 0;   x(s3=1) = 0;
% %
% % Parameters C, lam can be set.
% %
% % Stable if and only if lam < 3*pi^2*C/2 = 14.8044 for C = 1 (example
% % 53). The system is positive, so its L2 gain is the static gain of the
% % map w in L2 -> z: norm(G(0)) = sqrt(sum_k phat_k^2 / (C*mu_k - lam)^2),
% % mu_k = pi^2*(k1^2 + (k2-1/2)^2 + (k3-1/2)^2) and phat_k^2 the squared
% % integrals of the normalized modes sin(k1*pi*s1) sin((k2-1/2)*pi*s2)
% % cos((k3-1/2)*pi*s3): 2*((1-(-1)^k1)/(k1*pi))^2 * 2/((k2-1/2)*pi)^2 *
% % 2/((k3-1/2)*pi)^2. For C = 1, lam = 1: 0.0540507 (60 modes per
% % direction; 11/30/2026). With a uniform input w(t) in place of w(t,s)
% % the static gain is sum_k phat_k^2/(C*mu_k - lam) = 0.0442025.
% %---------------------------------------------------------------------% %

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - PIETOOLS_PDE_Ex_3D_Reaction_Diffusion_Disturbance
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
evalin('base','Hinf_gain = 1;');
evalin('base','Hinf_gain_form = ''P'';');   % form of the gain test

% Default parameters, overridden by the assignment strings in params
C = 1;  lam = 1;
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
x = pde_var([s1;s2;s3],[0,1;0,1;0,1]);
w = pde_var('in',1,[s1;s2;s3],[0,1;0,1;0,1]);
z = pde_var('out',1);
y = pde_var('sense',1);
PDE_t = [diff(x,'t')==C*(diff(x,s1,2)+diff(x,s2,2)+diff(x,s3,2)) + lam*x + w;
         z==int(x,[s1;s2;s3],[0,1;0,1;0,1]);
         y==int(x,[s1;s2;s3],[0,1;0,1;0,1]);
         subs(x,s1,0)==0;               subs(x,s1,1)==0;
         subs(x,s2,0)==0;               subs(diff(x,s2),s2,1)==0;
         subs(diff(x,s3),s3,0)==0;      subs(x,s3,1)==0];


% Example-specific settings: the light tier
st = lpisettings('light');

% No GUI representation of this system
if GUI~=0
    disp('No GUI representation available for this system.')
end

end
