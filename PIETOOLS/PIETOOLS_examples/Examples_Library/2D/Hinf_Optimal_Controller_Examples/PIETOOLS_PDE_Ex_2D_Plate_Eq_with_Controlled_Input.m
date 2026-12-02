function [PDE_t,st] = PIETOOLS_PDE_Ex_2D_Plate_Eq_with_Controlled_Input(GUI,params)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%% PIETOOLS PDE Examples
% INPUT
% - GUI:        Binary index {0,1} indicating whether or not a GUI
%               implementation of the example should be produced.
% - params:     Optional parameters for the example, that should be
%               specified as a cell of strings e.g. {'a=2;','r=0.1;'}.
%
% OUTPUT
% - PDE_t:      PDE structure defining the example system in the term-based
%               format.
% - st:         recommended settings (lpisettings structure).               % MMP, 12/02/2026
%
% %---------------------------------------------------------------------% %
% % Hinged Kirchhoff plate with viscous damping and a distributed actuator  % MMP, 12/02/2026
% % (Loyola 2025, arXiv:2511.17468),                                        % MMP, 12/02/2026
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
% MMP, 12/02/2026: help reduced to the interface and the model with its
%   reference (public release); notes on tests and development removed.
% MMP, 12/02/2026: estimated memory requirement of the stated settings.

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


% Example-specific settings: the light tier.                                % MMP, 12/02/2026
% Estimated memory requirement: about 7 GB.                                 % MMP, 12/02/2026
st = lpisettings('light');

% No GUI representation of this system
if GUI~=0
    disp('No GUI representation available for this system.')
end

end
