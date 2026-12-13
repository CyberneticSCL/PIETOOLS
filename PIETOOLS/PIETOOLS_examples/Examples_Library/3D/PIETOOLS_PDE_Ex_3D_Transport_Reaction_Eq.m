function [PDE_t,st] = PIETOOLS_PDE_Ex_3D_Transport_Reaction_Eq(GUI,params)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%% PIETOOLS PDE Examples
% INPUT
% - GUI:        Binary index {0,1} indicating whether or not a GUI
%               implementation of the example should be produced.
% - params:     Optional parameters for the example, that should be
%               specified as a cell of strings e.g. {'lam=2;'}.
%
% OUTPUT
% - PDE_t:      PDE structure defining the example system in the term-based
%               format.
% - st:         recommended settings (lpisettings structure).
%
% %---------------------------------------------------------------------% %
% % 3D transport equation with reaction:
% % PDE         x_{t}   = -(x_{s1} + x_{s2} + x_{s3}) + lam*x + w
% % OUT         z       = int_{[0,1]^3} x ds
% % With BCs    x(s1=0) = 0;   x(s2=0) = 0;   x(s3=0) = 0   (zero inflow).
% %
% % Parameter lam can be set (default 1/4).
% % Stable for every lam: every solution leaves the cube within unit time.
% %---------------------------------------------------------------------% %

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - PIETOOLS_PDE_Ex_3D_Transport_Reaction_Eq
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
evalin('base','stability_form = ''Q'';');   % form of the stability test

% Default parameters, overridden by the assignment strings in params
lam = 0.25;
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
PDE_t = [diff(x,'t')==-(diff(x,s1)+diff(x,s2)+diff(x,s3)) + lam*x + w;
         z==int(x,[s1;s2;s3],[0,1;0,1;0,1]);
         subs(x,s1,0)==0;   subs(x,s2,0)==0;   subs(x,s3,0)==0];


% Example-specific settings: the light tier.
% Estimated memory requirement: about 1 GB.
st = lpisettings('light');

% No GUI representation of this system
if GUI~=0
    disp('No GUI representation available for this system.')
end

end
