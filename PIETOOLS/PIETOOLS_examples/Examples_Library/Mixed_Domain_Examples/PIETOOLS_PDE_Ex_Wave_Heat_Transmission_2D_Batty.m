function [PDE_t,st] = PIETOOLS_PDE_Ex_Wave_Heat_Transmission_2D_Batty(GUI,params)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%% PIETOOLS PDE Examples
% INPUT
% - GUI:        Binary index {0,1} indicating whether or not a GUI
%               implementation of the example should be produced.
% - params:     Optional parameters for the example, that should be
%               specified as a cell of strings (this example has none).
%
% OUTPUT
% - PDE_t:      PDE structure defining the example system in the term-based
%               format.
% - st:         recommended settings (lpisettings structure).               % MMP, 12/02/2026
%
% %---------------------------------------------------------------------% %
% % Wave-heat transmission on two rectangles (Batty, Paunonen, Seifert
% % 2019): wave on [-1,0]x[0,1], heat on [0,1]x[0,1]:                       % MMP, 12/02/2026
% % PDE         u_{tt} = u_{xx} + u_{yy};   w_{t} = w_{xx} + w_{yy};
% % With BCs    u(t,-1,y) = 0;   u = 0 at y = 0, 1;
% %             w(t,1,y) = 0;    w = 0 at y = 0, 1;
% %             u_{t}(t,0,y) = w(t,0,y);   u_{x}(t,0,y) = w_{x}(t,0,y).
% %
% % Reflect the wave onto the unit square (s1 = -x, s2 = y) and let
% % v = u_{t}:                                                              % MMP, 12/02/2026
% % PDE         u_{t} = v;   v_{t} = u_{s1s1} + u_{s2s2};
% %             w_{t} = w_{s1s1} + w_{s2s2};       (s1,s2) in [0,1]^2
% % With BCs    u(t,1,s2) = 0;   v(t,1,s2) = 0;   w(t,1,s2) = 0;
% %             u_{s1}(t,0,s2) = -w_{s1}(t,0,s2);   w(t,0,s2) = v(t,0,s2);
% %             u = v = w = 0 at s2 = 0, 1.
% %
% % Stable, not exponentially stable: the energy decays as o(t^{-2/3}).     % MMP, 12/02/2026
% %---------------------------------------------------------------------% %

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - PIETOOLS_PDE_Ex_Wave_Heat_Transmission_2D_Batty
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
%
% If you modify this code, document all changes carefully and include date
% authorship, and a brief description of modifications
%
% For support, contact M. Peet, Arizona State University at mpeet@asu.edu
% Initial coding MMP - 11/17/2026
% MMP, 12/02/2026: help reduced to the interface and the model with its
%   reference (public release); notes on tests and development removed.
% MMP, 12/03/2026: the PDE in a mixed position-strain form, with the
%   strain e1 = u_{s1} as a state, in place of the form in u, v, w,
%   which does not certify at these settings; every solution of the
%   form in u, v, w, with e1 appended, solves the mixed form.
%   Slack lift degree at its minimum (st.lpi.ineq.dD = 0).
%   Estimated memory requirement added.

% Determine the location of this example file <-- DO NOT MOVE THE FILE
loc = mfilename('fullpath');
root = fileparts(loc);

% Initialize variables
pvar s1 s2

%%% Executive Function:
evalin('base','stability = 1;');
evalin('base','stability_form = ''Q'';');  % form of the stability test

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
% u = pde_var([s1;s2],[0,1;0,1],[2;2]);                                     % MMP, 12/03/2026 (was)
% v = pde_var([s1;s2],[0,1;0,1],[1;2]);           % 1st order in s1, 2nd in s2  % MMP, 12/03/2026 (was)
% w = pde_var([s1;s2],[0,1;0,1],[2;2]);                                     % MMP, 12/03/2026 (was)
% PDE_t = [diff(u,'t')==v;                                                  % MMP, 12/03/2026 (was)
%          diff(v,'t')==diff(u,s1,2)+diff(u,s2,2);                          % MMP, 12/03/2026 (was)
%          diff(w,'t')==diff(w,s1,2)+diff(w,s2,2);                          % MMP, 12/03/2026 (was)
%          subs(u,s1,1)==0;           subs(diff(u,s1),s1,0)==-subs(diff(w,s1),s1,0);  % MMP, 12/03/2026 (was)
%          subs(v,s1,1)==0;                                                 % MMP, 12/03/2026 (was)
%          subs(w,s1,1)==0;           subs(w,s1,0)==subs(v,s1,0);           % MMP, 12/03/2026 (was)
%          subs([u;v;w],s2,0)==0;     subs([u;v;w],s2,1)==0];               % MMP, 12/03/2026 (was)
% Mixed position-strain form: the strain e1 = u_{s1} is a state and u       % MMP, 12/03/2026
% has no derivative in s1, so v_{t} = e1_{s1} + u_{s2s2}, e1_{t} = v_{s1},  % MMP, 12/03/2026
% and u_{s1}(t,0,s2) = -w_{s1}(t,0,s2) reads e1(t,0,s2) = -w_{s1}(t,0,s2).  % MMP, 12/03/2026
% u(t,1,s2) = 0 is not imposed: v(t,1,s2) = 0 holds u(t,1,s2) at its        % MMP, 12/03/2026
% initial value.                                                            % MMP, 12/03/2026
u = pde_var([s1;s2],[0,1;0,1],[0;2]);                                       % MMP, 12/03/2026
e1 = pde_var([s1;s2],[0,1;0,1],[1;2]);                                      % MMP, 12/03/2026
v = pde_var([s1;s2],[0,1;0,1],[1;2]);                                       % MMP, 12/03/2026
w = pde_var([s1;s2],[0,1;0,1],[2;2]);                                       % MMP, 12/03/2026
PDE_t = [diff(u,'t')==v;                                                    % MMP, 12/03/2026
         diff(v,'t')==diff(e1,s1)+diff(u,s2,2);                             % MMP, 12/03/2026
         diff(e1,'t')==diff(v,s1);                                          % MMP, 12/03/2026
         diff(w,'t')==diff(w,s1,2)+diff(w,s2,2);                            % MMP, 12/03/2026
         subs(u,s2,0)==0;           subs(u,s2,1)==0;                        % MMP, 12/03/2026
         subs(e1,s1,0)==-subs(diff(w,s1),s1,0);                             % MMP, 12/03/2026
         subs(e1,s2,0)==0;          subs(e1,s2,1)==0;                       % MMP, 12/03/2026
         subs(v,s1,1)==0;           subs(v,s2,0)==0;     subs(v,s2,1)==0;   % MMP, 12/03/2026
         subs(w,s1,1)==0;           subs(w,s1,0)==subs(v,s1,0);             % MMP, 12/03/2026
         subs(w,s2,0)==0;           subs(w,s2,1)==0];                       % MMP, 12/03/2026


% Example-specific settings: the light tier
% Estimated memory requirement: about 7 GB.                                 % MMP, 12/03/2026
st = lpisettings('light');
st.lpi.ineq.dD = 0;                     % slack lift degree at its minimum  % MMP, 12/03/2026

% No GUI representation of this system
if GUI~=0
    disp('No GUI representation available for this system.')
end

end
% @article{batty2019optimal,
%   title={Optimal energy decay for the wave-heat system on a rectangular domain},
%   author={Batty, Charles J K and Paunonen, Lassi and Seifert, David},
%   journal={SIAM Journal on Mathematical Analysis},
%   volume={51},
%   number={2},
%   pages={808--819},
%   year={2019},
%   doi={10.1137/18M1195796},
%   note={arXiv:1803.05405}
% }
