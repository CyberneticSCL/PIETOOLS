function [PDE_t,st] = PIETOOLS_PDE_Ex_2D_Wave_Eq_Disturbance(GUI,params)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%% PIETOOLS PDE Examples
% INPUT
% - GUI:        Binary index {0,1} indicating whether or not a GUI
%               implementation of the example should be produced.
% - params:     Optional parameters for the example, that should be
%               specified as a cell of strings e.g. {'a=2;','c=1;'}.
%
% OUTPUT
% - PDE_t:      PDE structure defining the example system in the term-based
%               format.
% - st:         recommended settings (lpisettings structure).               % MMP, 12/02/2026
%
% %---------------------------------------------------------------------% %
% % 2D damped wave equation, first-order form (the undamped wave is         % MMP, 12/02/2026
% % Example 1 of M. M. Peet, arXiv:2603.17536, 2026):                       % MMP, 12/02/2026
% % PDE         x1_{t}  = x2
% %             x2_{t}  = c^2*(x1_{s1s1} + x1_{s2s2}) - 2*a*x2 + w
% % OUT         z       = int_{[0,1]^2} x1 ds
% % With BCs    x1 = 0 on every edge of [0,1]^2.
% %
% % Parameters c (wave speed) and a (damping) can be set.
% % Exponentially stable if and only if a > 0; gamma = 0.0937 for a = c = 1. % MMP, 12/02/2026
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
% MMP, 12/02/2026: help reduced to the interface and the model with its
%   reference (public release); notes on tests and development removed.
% MMP, 12/02/2026: estimated memory requirement of the stated settings;
%                'on the workstation' removed.
% MMP, 12/03/2026: slack lift degree dD = 2 (the tier has 1), with which the
%   gain test certifies; memory estimate of these settings.

% Initialize variables
pvar s1 s2

%%% Executive Function:
evalin('base','stability = 1;');
evalin('base','stability_form = ''Q'';');   % form of the stability test    % MMP, 12/02/2026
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


% Example-specific settings: the light tier.                                % MMP, 12/02/2026
% Estimated memory requirement: about 14 GB.                                % MMP, 12/03/2026
st = lpisettings('light');
st.lpi.ineq.dD = 2;                     % slack lift degree Dmin + 2        % MMP, 12/03/2026

% No GUI representation of this system
if GUI~=0
    disp('No GUI representation available for this system.')
end

end
