function [PDE_t,st] = PIETOOLS_PDE_Ex_3D_Transport_Reaction_Eq(GUI,params)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%% PIETOOLS PDE Examples
% [PDE_t,ST] = PIETOOLS_PDE_EX_3D_TRANSPORT_REACTION_EQ(GUI,PARAMS)
% returns the 3-D transport equation with reaction below, with a
% distributed disturbance w, the integral output z and zero inflow
% conditions, as a 'pde_struct' object, and the recommended settings ST
% of its test. It sets stability = 1 and stability_form = 'Q' (the direct
% form) in the base workspace; a nonzero GUI prints
% that no GUI representation exists.
%
% INPUT
% - GUI:        Binary index {0,1} indicating whether or not a GUI
%               implementation of the example should be produced.
% - params:     Optional parameters for the example, that should be
%               specified as a cell of strings e.g. {'lam=2;'}.
%
% OUTPUT
% - PDE_t:      PDE structure defining the example system in the term-based
%               format.
% - st:         recommended settings (lpisettings structure) for the tests
%               this file names.
%
% %---------------------------------------------------------------------% %
% % 3D transport equation with reaction:
% % PDE         x_{t}   = -(x_{s1} + x_{s2} + x_{s3}) + lam*x + w
% % OUT         z       = int_{[0,1]^3} x ds
% % With BCs    x(s1=0) = 0;   x(s2=0) = 0;   x(s3=0) = 0   (zero inflow).
% %
% % Parameter lam can be set (default 1/4). A quadratic Lyapunov certificate
% % needs a multiplier growing with lam: the storage row of every tier in
% % 2-D and 3-D carries a constant multiplier, with which no lam > 0 is
% % certified; the direct form 'Q' certifies lam = 1/4 at light (11/30/2026).
% %
% % Along the characteristics s + t*(1,1,1) every solution leaves the cube
% % within unit time, so the semigroup is nilpotent: the system is stable
% % for every lam (no spectrum), and a quadratic Lyapunov certificate needs
% % a multiplier growing with lam (in 1-D a constant multiplier certifies
% % lam < 1/2 only). The system is positive, so its L2 gain is the static
% % gain: with w in L2 and z = int x, the static map is z = int g(eta) w(eta)
% % with g(eta) = (exp(lam*(1 - max(eta))) - 1)/lam, so the gain is the L2
% % norm of g, sqrt(int_0^1 3 v^2 ((exp(lam*(1-v)) - 1)/lam)^2 dv):
% % 0.337069 (lam = 1/4), 0.360272 (lam = 1/2), 0.415223 (lam = 1),
% % 0.573638 (lam = 2), 0.840819 (lam = 3); 0.316228 at lam = 0.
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
evalin('base','stability_form = ''Q'';');   % the direct form: the storage form 'P' needs a multiplier of theta-length 2 and cap_delta 2 (5M variables)
% evalin('base','Hinf_gain = 1;');          % the gain is open in 3-D: 'P' infeasible, 'Q' unknown at light (11/30/2026)
% evalin('base','Hinf_gain_form = ''P'';');

% Default parameters, overridden by the assignment strings in params
lam = 0.25;   % the direct form at light certifies lam = 0.25 and not lam = 0.5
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


% Example-specific settings: the light tier, with the direct form named
% above. The storage form certifies lam = 1 with the multiplier of
% theta-length 2, st.lpi.pos.len_sos{3}(1,:) = [2 2 2] (the pair cap then
% follows, exec_tools), at 5.15M SDP variables: 126 min on 16 cores of a
% 96 GB node (11/30/2026), beyond a workstation; the same setting certifies
% lam = 1/2 (143 min) and bounds the gain at lam = 1/4 by 0.4703 (exact
% 0.3371; 5.3M variables, 3.7 h).
st = lpisettings('light');

% No GUI representation of this system
if GUI~=0
    disp('No GUI representation available for this system.')
end

end
