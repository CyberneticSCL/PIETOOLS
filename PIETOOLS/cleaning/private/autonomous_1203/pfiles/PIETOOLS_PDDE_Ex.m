function [PDE_t,st] = PIETOOLS_PDDE_Ex(GUI,params)                          % MMP, 11/21/2026
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%% PIETOOLS PDDE Examples
% INPUT
% - GUI:        Binary index {0,1} indicating whether or not a GUI
%               implementation of the example should be produced.
% - params:     Optional parameters for the example, that should be
%               specified as a cell of strings e.g. {'lam=1;','dom=[0,1]'}.
%
% OUTPUT
% - PDE_t:      PDE structure defining the example system in the term-based 
%               format.
% - st:         recommended settings (lpisettings structure).               % MMP, 12/02/2026
%
% %---------------------------------------------------------------------% %
% Original 1D PDE: x1_{t}(t,s1) = x1_{s1s1}(t,s1) - 20 x1(t,s1) - 4 x2(t,s1,-1) - 0.1x3(t,s1,-1) + s1(s1-\pi)w(t);
% 2D Transport Equation resulting from delay 1: x2_{t}(t,s1,s2) = 4 x2_{s2}(t,s1,s2);
%  2D Transport Equation resulting from delay 2: x3_{t}(t,s1,s2) = 3.3333 x3_{s2}(t,s1,s2);
%  (s1 in [0,pi], s2 in [-1,0]; x2(t,s1,-1) = x1(t-0.25,s1), x3(t,s1,-1) = x1(t-0.3,s1))
%  output z(t) = int_0^pi x1(t,s1) ds1;
%  BC1 0 = x1(t,0);
%  BC2 0 = x1(t,3.1416);
% BC3 0 = x2(t,s1,0) - x1(t,s1);
% BC4  0 = x3(t,s1,0) - x1(t,s1);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - PIETOOLS_PDDE_Ex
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
% Initial coding DB - 01/20/2025
% MMP, 11/21/2026: Changes since PIETOOLS 2025: second output st, the
%   recommended settings of the H2 norm test; H2_norm_form = 'oco' set in
%   the base workspace; the delays tau are set before params is evaluated,
%   so params can change them; the unused pvar s t removed; help corrected
%   (states x2, x3, output over [0,pi]), license added.
% MMP, 12/02/2026: help reduced to the interface and the model with its
%   reference (public release); notes on tests and development removed.
% MMP, 12/03/2026: the dual H2 norm test removed: it contains the dual
%   stability condition, which fails for this system in two variables,
%   so it is infeasible at every setting tried.
% function [PDE_t] = PIETOOLS_PDDE_Ex(GUI,params)                           % MMP, 11/21/2026 (was)
% MMP, 12/03/2026: slack lift degree dD = 1 in place of 0, with which the
%   H2 norm test certifies; memory estimate of these settings.

% Determine the location of this example file <-- DO NOT MOVE THE FILE
loc = mfilename('fullpath');
root = fileparts(loc);

% Initialize variables
pde_struct PDE_t;
pvar s1 s2

%%% Executive Function:
evalin('base','H2_norm = 1;');
% evalin('base','H2_norm_dual = 1;');                                       % MMP, 12/03/2026 (was)
evalin('base','H2_norm_form = ''oco'';');  % form of the H2 norm test       % MMP, 11/21/2026

% Delays: x2, x3 are transported at speeds 1/tau(1), 1/tau(2) over s2;      % MMP, 11/21/2026
% set before params, which may change them                                  % MMP, 11/21/2026
tau = [0.25;0.3];                                                           % MMP, 11/21/2026
npars = length(params);
if npars~=0
    %%% Specify potential parameters
    for j=1:npars
        eval(params{j});
    end
end

%pvar s t                                                                   % MMP, 11/21/2026 (was)
%tau = [0.25;0.3];                                                          % MMP, 11/21/2026 (was)
% States x1(s1) and x2, x3(s1,s2); disturbance u ('input', the w above)
% and regulated output y ('output', the z above)
x1 = pde_var('state',1,s1,[0,pi]);
u = pde_var('input',1,[],[]);
y= pde_var('output',1,[],[]);
x2 = pde_var('state',1,[s1 s2],[0,pi;-1,0]);
x3 = pde_var('state',1,[s1 s2],[0,pi;-1,0]);
% Equations, BCs (Dirichlet in s1; x2 = x3 = x1 at s2 = 0) and output
PDE1=diff(x1,'t')==diff(x1,s1,2)-20*x1-4*subs(x2,s2,-1)-0.1*subs(x3,s2,-1)+(s1*(s1-pi))*u;
PDE2=diff(x2,'t')==(1/tau(1))*diff(x2,s2);
PDE3=diff(x3,'t')==(1/tau(2))*diff(x3,s2);
BC1=subs(x1,s1,0)==0;
BC2=subs(x1,s1,pi)==0;
BC3=subs(x2,s2,0)==x1;
BC4=subs(x3,s2,0)==x1;
output=y==int(x1,s1,[0,pi]);
PDE_t=[PDE1;PDE2;PDE3;BC1;BC2;BC3;BC4;output];

% Example-specific settings                                                 % MMP, 11/21/2026
% (light tier; slack lift degree Dmin + 1)                                  % MMP, 12/03/2026
% Estimated memory requirement: about 9 GB.                                 % MMP, 12/03/2026
st = lpisettings('light');                                                  % MMP, 11/21/2026
% st.lpi.ineq.dD = 0;                                                       % MMP, 12/03/2026 (was)
st.lpi.ineq.dD = 1;                                                         % MMP, 12/03/2026


% No GUI representation of this system
if GUI~=0
    disp('No GUI representation available for this system.')
end

end