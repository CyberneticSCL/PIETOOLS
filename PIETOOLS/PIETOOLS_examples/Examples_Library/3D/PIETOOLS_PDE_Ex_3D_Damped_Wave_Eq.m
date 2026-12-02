function [PDE_t,st] = PIETOOLS_PDE_Ex_3D_Damped_Wave_Eq(GUI,params)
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
% % 3D damped wave equation, first-order form:
% % PDE         x1_{t}  = x2
% %             x2_{t}  = c^2*(x1_{s1s1} + x1_{s2s2} + x1_{s3s3}) - 2*a*x2 + w
% % OUT         z       = int_{[0,1]^3} x1 ds
% % With BCs    x1 = x2 = 0 at s_j = 0,  x1_{s_j} = x2_{s_j} = 0 at s_j = 1,
% %             j = 1, 2, 3   (dirichlet = 1: x1 = x2 = 0 on every face).
% %
% % Parameters c (wave speed), a (damping) and dirichlet can be set.
% % Exponentially stable if and only if a > 0.                              % MMP, 12/02/2026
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
% MMP, 12/02/2026: help reduced to the interface and the model with its
%   reference (public release); notes on tests and development removed.
% MMP, 12/02/2026: estimated memory requirement of the stated settings, in
%                place of the note on a compute node and a workstation.

% Initialize variables
pvar s1 s2 s3

%%% Executive Function:
evalin('base','stability = 1;');
evalin('base','stability_form = ''Q'';');   % form of the stability test    % MMP, 12/02/2026
evalin('base','Hinf_gain = 0;');                                            % MMP, 12/02/2026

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
% slack one weight degree below the plain term and the lift at its least    % MMP, 12/02/2026
% degree.                                                                   % MMP, 12/02/2026
% Estimated memory requirement: about 14 GB.                                % MMP, 12/02/2026
st = lpisettings('light');
st.lpi.ineq.psatz{3} = 'faces1';
st.lpi.ineq.dD = [1 1 0];

% No GUI representation of this system
if GUI~=0
    disp('No GUI representation available for this system.')
end

end
