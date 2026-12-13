% This document illustrates how nonlinear PDEs can be declared in PIETOOLS,
% and converted to nonlinear PIEs, as in Chapter 4 of the PIESOS manual.
% The script declares the Fisher equation
%   u_{t} = u_{ss} + r*u + u^2,     u(t,0) = u(t,1) = 0,
% with r=9, converts it to a nonlinear PIE
%   d_t (T*x)(t) = f(x(t)),
% and extracts the fundamental state x, the operator T, and the
% distributed polynomial f, as well as the PDE state u as a 'polyopvar'
% object. Lines without a semicolon print the corresponding results.

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIESOS - Code Illustrations
%
% Copyright (C)2026  PIETOOLS Team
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
% If you modify this code, make sure to change the code in the manual as
% well, and vice versa. Document all changes carefully and include date
% authorship, and a brief description of modifications
%
% For support, contact M. Peet, Arizona State University at mpeet@asu.edu
% DJ, 12/02/2026: Initial coding;

clear; clc;

%% 4.1 Declaring Nonlinear PDEs
% Fisher equation: u_t = u_ss + r*u + u^2, u(t,0) = u(t,1) = 0
clear stateNameGenerator
pvar t s
r = 9;
u = pde_var(s,[0,1]);
PDE = [diff(u,t)==diff(u,s,2)+r*u+u^2;
       subs(u,s,0)==0;
       subs(u,s,1)==0]

% Other nonlinear terms, e.g. Burgers' equation: u_t = u_ss - u*u_s
PDE_burgers = [diff(u,t)==diff(u,s,2)-u*diff(u,s);
               subs(u,s,0)==0;
               subs(u,s,1)==0];


%% 4.3 Converting Nonlinear PDEs to PIEs
% d_t (T*x)(t) = f(x(t)), with f(x) = (I+r*T)*x + (T.T)*(x o x)
PIE = convert(PDE,'silent')
PIE.f.C{1,1}
PIE.f.C{1,2}

% Fundamental state x, operator T, and right-hand side f
x = PIE.x;      T = PIE.T;      f = PIE.f;

% PDE state u as a state variable named as in the PIE, and in terms of
% the fundamental state, u = T*x
upde = polyopvar(u,PIE);
ux = polyopvar(u,PIE,'pie');
