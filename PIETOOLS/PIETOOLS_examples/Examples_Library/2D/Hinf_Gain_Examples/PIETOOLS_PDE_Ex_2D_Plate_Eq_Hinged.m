function [PDE_t,st] = PIETOOLS_PDE_Ex_2D_Plate_Eq_Hinged(GUI,params)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%% PIETOOLS PDE Examples
% INPUT
% - GUI:        Binary index {0,1} indicating whether or not a GUI
%               implementation of the example should be produced.
% - params:     Optional parameters for the example, that should be
%               specified as a cell of strings e.g. {'a=2;'}.
%
% OUTPUT
% - PDE_t:      PDE structure defining the example system in the term-based
%               format.
% - st:         recommended settings (lpisettings structure).               % MMP, 12/02/2026
%
% %---------------------------------------------------------------------% %
% % Hinged Kirchhoff plate with viscous damping (Loyola 2025,               % MMP, 12/02/2026
% % arXiv:2511.17468; Lagnese 1989, Boundary Stabilization of Thin Plates): % MMP, 12/02/2026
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
% %
% % Parameter a (the damping, > 0) can be set.
% % Exponentially stable for a > 0; gamma = 0.2161 for a = 1.               % MMP, 12/02/2026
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
% MMP, 12/02/2026: help reduced to the interface and the model with its
%   reference (public release); notes on tests and development removed.
% MMP, 12/02/2026: estimated memory requirement of the stated settings.
% MMP, 12/03/2026: slack lift degree dD = 1 in place of 0, with which
%   the gain bound certifies with the bound fixed 1 % above its minimum;
%   the memory estimate of these settings.

% Initialize variables
pvar s1 s2

%%% Executive Function:
evalin('base','stability = 1;');
evalin('base','stability_form = ''Q'';');   % form of the stability test    % MMP, 12/02/2026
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
% multiplier and 1 in the integral kernels and the slack lift at its        % MMP, 12/02/2026
% least degree.                                                             % MMP, 12/02/2026
% Estimated memory requirement: about 12 GB.                                % MMP, 12/03/2026
st = lpisettings('light');
st.sop.deg_Q{2} = [0 1 1];
% st.lpi.ineq.dD = 0;                                                       % MMP, 12/03/2026 (was)
st.lpi.ineq.dD = 1;                                                         % MMP, 12/03/2026

% No GUI representation of this system
if GUI~=0
    disp('No GUI representation available for this system.')
end

end
