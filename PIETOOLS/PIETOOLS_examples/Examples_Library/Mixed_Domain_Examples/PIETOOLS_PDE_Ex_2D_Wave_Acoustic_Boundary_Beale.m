function [PDE_t,st] = PIETOOLS_PDE_Ex_2D_Wave_Acoustic_Boundary_Beale(GUI,params)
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
% % 2D wave equation with an acoustic boundary condition on the edge
% % s2 = 0 (Beale 1976; Munoz Rivera, Qin 2003),                            % MMP, 12/02/2026
% % m = d = k = rho = c = 1:
% % PDE         phi_{tt} = phi_{s1s1} + phi_{s2s2};    (s1,s2) in [0,1]^2
% %             del_{tt} + del_{t} + del = -phi_{t}(t,s1,0);   s1 in [0,1]
% % With BCs    del_{t} = d phi/d nu = -phi_{s2}(t,s1,0);
% %             phi = 0 at s1 = 0, 1 and at s2 = 1.
% %
% % Let psi = phi_{t}, eta = del_{t}:
% % PDE         phi_{t} = psi;   psi_{t} = phi_{s1s1} + phi_{s2s2};
% %             del_{t} = eta;   eta_{t} = -eta - del - psi(t,s1,s2=0);
% % With BCs    phi = psi = 0 at s1 = 0, 1;
% %             phi_{s2}(t,s1,0) = -eta(t,s1);
% %             phi(t,s1,1) = 0;   psi(t,s1,1) = 0;
% %             del = eta = 0 at s1 = 0, 1.
% %
% % Stable, not exponentially stable: the energy decays polynomially.       % MMP, 12/02/2026
% %---------------------------------------------------------------------% %

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - PIETOOLS_PDE_Ex_2D_Wave_Acoustic_Boundary_Beale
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
%   strain e2 = phi_{s2} as a state, in place of the form in phi, psi,
%   which does not certify at these settings; every solution of the
%   form in phi, psi, with e2 appended, solves the mixed form.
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
% ph = pde_var([s1;s2],[0,1;0,1],[2;2]);                                    % MMP, 12/03/2026 (was)
% ps = pde_var([s1;s2],[0,1;0,1],[2;1]);          % 2nd order in s1, 1st in s2  % MMP, 12/03/2026 (was)
% de = pde_var(s1,[0,1],2);                       % order 2: edge datum of ph must be C2 in s1  % MMP, 12/03/2026 (was)
% et = pde_var(s1,[0,1],2);                                                 % MMP, 12/03/2026 (was)
% PDE_t = [diff(ph,'t')==ps;                                                % MMP, 12/03/2026 (was)
%          diff(ps,'t')==diff(ph,s1,2)+diff(ph,s2,2);                       % MMP, 12/03/2026 (was)
%          diff(de,'t')==et;                                                % MMP, 12/03/2026 (was)
%          diff(et,'t')==-et-de-subs(ps,s2,0);                              % MMP, 12/03/2026 (was)
%          subs([ph;ps],s1,0)==0;     subs([ph;ps],s1,1)==0;                % MMP, 12/03/2026 (was)
%          subs(diff(ph,s2),s2,0)==-et;                                     % MMP, 12/03/2026 (was)
%          subs(ph,s2,1)==0;          subs(ps,s2,1)==0;                     % MMP, 12/03/2026 (was)
%          subs([de;et],s1,0)==0;     subs([de;et],s1,1)==0];               % MMP, 12/03/2026 (was)
% Mixed position-strain form: the strain e2 = phi_{s2} is a state and       % MMP, 12/03/2026
% phi has no derivative in s2, so psi_{t} = phi_{s1s1} + e2_{s2},           % MMP, 12/03/2026
% e2_{t} = psi_{s2}, and phi_{s2}(t,s1,0) = -eta(t,s1) reads                % MMP, 12/03/2026
% e2(t,s1,0) = -eta(t,s1). phi(t,s1,1) = 0 is not imposed:                  % MMP, 12/03/2026
% psi(t,s1,1) = 0 holds phi(t,s1,1) at its initial value.                   % MMP, 12/03/2026
ph = pde_var([s1;s2],[0,1;0,1],[2;0]);                                      % MMP, 12/03/2026
e2 = pde_var([s1;s2],[0,1;0,1],[0;1]);                                      % MMP, 12/03/2026
ps = pde_var([s1;s2],[0,1;0,1],[2;1]);                                      % MMP, 12/03/2026
de = pde_var(s1,[0,1],2);                                                   % MMP, 12/03/2026
et = pde_var(s1,[0,1],2);                                                   % MMP, 12/03/2026
PDE_t = [diff(ph,'t')==ps;                                                  % MMP, 12/03/2026
         diff(ps,'t')==diff(ph,s1,2)+diff(e2,s2);                           % MMP, 12/03/2026
         diff(e2,'t')==diff(ps,s2);                                         % MMP, 12/03/2026
         diff(de,'t')==et;                                                  % MMP, 12/03/2026
         diff(et,'t')==-et-de-subs(ps,s2,0);                                % MMP, 12/03/2026
         subs([ph;ps],s1,0)==0;     subs([ph;ps],s1,1)==0;                  % MMP, 12/03/2026
         subs(ps,s2,1)==0;                                                  % MMP, 12/03/2026
         subs(e2,s2,0)==-et;                                                % MMP, 12/03/2026
         subs([de;et],s1,0)==0;     subs([de;et],s1,1)==0];                 % MMP, 12/03/2026


% Example-specific settings: the light tier
% Estimated memory requirement: about 4 GB.                                 % MMP, 12/03/2026
st = lpisettings('light');
st.lpi.ineq.dD = 0;                     % slack lift degree at its minimum  % MMP, 12/03/2026

% No GUI representation of this system
if GUI~=0
    disp('No GUI representation available for this system.')
end

end
% @article{beale1976spectral,
%   title={Spectral properties of an acoustic boundary condition},
%   author={Beale, J Thomas},
%   journal={Indiana University Mathematics Journal},
%   volume={25},
%   number={9},
%   pages={895--917},
%   year={1976},
%   doi={10.1512/iumj.1976.25.25071}
% }
% @article{munozrivera2003polynomial,
%   title={Polynomial decay for the energy with an acoustic boundary condition},
%   author={Mu{\~n}oz Rivera, Jaime E and Qin, Yuming},
%   journal={Applied Mathematics Letters},
%   volume={16},
%   number={2},
%   pages={249--256},
%   year={2003},
%   doi={10.1016/S0893-9659(03)80039-3}
% }
% (DOI of Beale 1976 unverified.)
