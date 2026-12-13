% PIESOS_DEMO7_set_containment.m
%
% This document illustrates how PIESOS can be used to verify that one set
% of functions is contained in another. Such containments arise e.g. in
% the analysis of PDEs with saturating actuators, where a sublevel set of a
% Lyapunov functional must lie in a set on which the saturated input
% satisfies a sector condition [1]-[3].
%
% To verify that the unit ball {x in L_2[0,1] | ||x||^2 <= 1} is contained
% in {x | |g(x)| <= theta}, for a functional g and bound theta, we look for
% distributed SOS polynomials s_{+} and s_{-} such that
%   theta - g(x) - s_{+}(x)*(1-||x||^2)   and
%   theta + g(x) - s_{-}(x)*(1-||x||^2)   are distributed SOS in x.
% Then, for ||x||^2 <= 1, theta - g(x) >= s_{+}(x)*(1-||x||^2) >= 0 and,
% likewise, theta + g(x) >= 0.
%
% Taking g0(x) = 2*int_0^1 x(s) ds, we minimize theta in two tests:
%   1.  g = g0: the feedback u = g0(x) does not saturate an actuator with
%       bound theta on the ball. By Cauchy-Schwarz, the minimum is
%       theta = 2, attained at x(s) = 1.
%   2.  g = g0 + g1, optimizing also over a distributed polynomial g1 with
%       terms of degree 2 and 3 in x: the generalized sector condition
%       with g1 holds on the ball [1],[3] (cf. the SOSTOOLS demo
%       sosdemo10). The minimum is theta = 2/3, for
%       g1(x) = -(8/3)*(int_0^1 x(s) ds)^3. Terms of degree 1 are
%       excluded, as g1 = -g0 would trivially give theta = 0.
%
% The references are listed at the end of this file.

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - PIESOS_DEMO7_set_containment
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
% DJ, 12/12/2026: Initial coding;

clc; clear;
echo on

% =============================================
% === Declare the problem data

% % The spatial variable s on [0,1], and the distributed variable x
pvar s
dom = [0,1];
x = polyopvar('x',s,dom);

% % The functional g0(x) = 2*int_0^1 x(s) ds, and 1-||x||^2, which is
% % nonnegative on the unit ball
g0 = 2*int(x);
B = 1 - x'*x;

% % The multipliers s_{+} and s_{-} are distributed SOS polynomials in the
% % monomials 1 and x, with constant kernels and coefficients
Zs = dmonomials(x,[0;1]);

sol_opts.simplify = true;       % simplify SDP before solving


% =============================================
% === Test 1: |g0(x)| <= theta on the unit ball

% % Initialize the program, with theta as decision variable, and minimize
% % theta
dpvar theta
prog = piesos_program(x,theta);
prog = piesos_setobj(prog,theta);

% % Declare the multipliers s_{+} and s_{-}
[prog,s_p] = piesos_sosvar(prog,Zs);
[prog,s_m] = piesos_sosvar(prog,Zs);

% % Enforce theta -/+ g0(x) - s_{+/-}(x)*(1-||x||^2) >= 0 as distributed
% % SOS constraints
prog = piesos_ineq(prog,theta - g0 - s_p*B);
prog = piesos_ineq(prog,theta + g0 - s_m*B);

% % Solve and retrieve the solution
prog_sol = piesos_solve(prog,sol_opts);
theta_g0 = double(piesos_getsol(prog_sol,theta));


% =============================================
% === Test 2: |g0(x)+g1(x)| <= theta on the unit ball, for some g1

% % Initialize the program, with theta as decision variable, and minimize
% % theta
prog = piesos_program(x,theta);
prog = piesos_setobj(prog,theta);

% % Declare g1 as a functional acting on the distributed monomials
% % x(s1)*x(s2) and x(s1)*x(s2)*x(s3), with constant kernels (degs=0) in
% % the integrals
Z1 = [otimes(x,x); otimes(otimes(x,x),x)];
g1_opts.degs = 0;
[prog,g1] = piesos_polyvar(prog,Z1,g1_opts);
g = g0 + g1;

% % Declare the multipliers s_{+} and s_{-}
[prog,s_p] = piesos_sosvar(prog,Zs);
[prog,s_m] = piesos_sosvar(prog,Zs);

% % Enforce theta -/+ g(x) - s_{+/-}(x)*(1-||x||^2) >= 0 as distributed SOS
% % constraints
prog = piesos_ineq(prog,theta - g - s_p*B);
prog = piesos_ineq(prog,theta + g - s_m*B);

% % Solve and retrieve the solution
prog_sol = piesos_solve(prog,sol_opts);
theta_g = double(piesos_getsol(prog_sol,theta));

echo off

fprintf('\n |g0(x)| <= %.6g was verified for all x with ||x|| <= 1.\n',theta_g0)
fprintf(' The smallest possible bound is 2, for x(s) = 1.\n')
fprintf('\n |g0(x)+g1(x)| <= %.6g was verified for all x with ||x|| <= 1, for the g1 found.\n',theta_g)
fprintf(' The smallest possible bound is 2/3 = %.6g, for g1(x) = -(8/3)*(int_0^1 x(s) ds)^3.\n',2/3)



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% References %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% % [1] - Set containment certified by an SOS matrix, for polynomial
% %       control laws subject to actuator saturation (SOSTOOLS sosdemo10)
% @article{valmorbida2013design,
%   title={Design of polynomial control laws for polynomial systems subject
%          to actuator saturation},
%   author={Valmorbida, Giorgio and Tarbouriech, Sophie and
%           Garcia, Germain},
%   journal={IEEE Transactions on Automatic Control},
%   volume={58},
%   number={7},
%   pages={1758--1770},
%   year={2013}
% }
%
% % [2] - Region of attraction of an unstable heat equation with saturated
% %       control
% @article{mironchenko2021local,
%   title={Local stabilization of an unstable parabolic equation via
%          saturated controls},
%   author={Mironchenko, Andrii and Prieur, Christophe and Wirth, Fabian},
%   journal={IEEE Transactions on Automatic Control},
%   volume={66},
%   number={5},
%   pages={2162--2176},
%   year={2021}
% }
%
% % [3] - Generalized sector condition for a reaction-diffusion equation
% %       with saturated actuation
% @article{lhachemi2023local,
%   title={Local output feedback stabilization of a reaction-diffusion
%          equation with saturated actuation},
%   author={Lhachemi, Hugo and Prieur, Christophe},
%   journal={IEEE Transactions on Automatic Control},
%   volume={68},
%   number={1},
%   pages={564--571},
%   year={2023}
% }
