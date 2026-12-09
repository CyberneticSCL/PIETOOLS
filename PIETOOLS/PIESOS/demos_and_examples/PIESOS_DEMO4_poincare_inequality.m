% PIESOS_DEMO4_poincare_inequality.m
%
% This document illustrates how PIESOS can be used to compute the Poincare
% constant in L_p, for even p. This is the smallest c such that
%   ||u||_p <= c*||u_{s}||_p     for all u with u_{s} in L_p[0,L], u(0)=0,
% where ||u||_p = (int_0^L |u(s)|^p ds)^(1/p). We pose this as an
% optimization program
%   min_{gam}   gam,
%      s.t.     gam*int_0^L u_{s}^p ds - int_0^L u^p ds >= 0,   for all u,
% where now c = gam^(1/p). For even p, both integrals are polynomials in u.
% To solve, we declare the boundary value problem
%   u_{s} = v,      u(0) = 0,       v in L_p[0,L],
% and convert it to obtain the map u = T*v, (T*v)(s) = int_0^s v(t) dt.
% The inequality is then a distributed polynomial inequality of degree p
% in the state v, free of boundary conditions. We enforce it as
%   gam*int_0^L u_{s}^p ds - int_0^L u^p ds = g(v),
% for g a distributed sum of squares (SOS) in the products of p/2 of the
% functions v, u = int_0^s v, and w = int_s^L v.
%
% The exact constant is c = 2*L/pi_p, with
%   pi_p = 2*pi*(p-1)^(1/p)/(p*sin(pi/p)),      (pi_2 = pi),
% attained by a quarter period of the p-sine function. By reflection about
% s=L, this is also the Poincare constant for Dirichlet conditions
% u(0) = u(2L) = 0 on [0,2L], whose extremal is symmetric about s=L.
%

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - PIESOS_DEMO4_poincare_inequality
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
% DJ, 12/08/2026: Initial coding;

clc; clear; clear stateNameGenerator
echo on

% =============================================
% === Declare parameters

% Exponent p (even) of the L_p norm, and length L of the domain [0,L]
p = 4;
L = 1;


% =============================================
% === Declare the integrals

% % Declare the BVP
% %     u_{s} = v,      u(0) = 0
pvar s
u = pde_var(s,[0,L],1);         % u in W^{1,p}[0,L]
BVP = subs(u,s,0)==0;

% % Convert the BVP to obtain the state v = u_{s}, and u = T*v, with
% %     (T*v)(s) = int_0^s v(t) dt
PIE = convert(BVP,'nonlinear');
v = PIE.x;
u = PIE.T*v;
u_s = diff(u,s);                % u_{s} = v

% % Declare the integrals of u^p and u_{s}^p, as the squared L_2 norms of
% % u^(p/2) and u_{s}^(p/2)
u_q = u.^(p/2);
us_q = u_s.^(p/2);
int_u = u_q'*u_q;               % int_0^L u^p ds
int_us = us_q'*us_q;            % int_0^L u_{s}^p ds


% =============================================
% === Declare the PIESOS program

% % Initialize the program, with the state v and the bound gam as
% % variables, and minimize gam
dpvar gam
prog = piesos_program(v,gam);
prog = piesos_setobj(prog,gam);

% % Enforce gam*int u_{s}^p - int u^p >= 0, as
% %     gam*int u_{s}^p - int u^p = int_0^L Z(s)'*Q(s)*Z(s) ds,
% % with Q(s) >= 0 on [0,L], and Z(s) the distinct products of p/2 of the
% % functions v, u = int_0^s v and w = int_s^L v
% %   degs.in:    degree 0 of the kernels of the integrals of v in Z;
% %   degs.out:   degree of the monomials in s used to parameterize Q;
% %   psatz:      allow multipliers s and L-s in the parameterization of Q,
% %               so that Q need only be positive semidefinite on [0,L]
ineq_opts.degs = struct('in',0,'out',4);
ineq_opts.psatz = 1;
prog = piesos_ineq(prog,gam*int_us-int_u,ineq_opts);

% % Solve and retrieve the solution
sol_opts.simplify = true;       % simplify SDP before solving
prog_sol = piesos_solve(prog,sol_opts);
poincare_constant = double(piesos_getsol(prog_sol,gam))^(1/p);

echo off

pi_p = 2*pi*(p-1)^(1/p)/(p*sin(pi/p));
fprintf('\n If successful, %.6g is an upper bound on the L_%d Poincare constant on [0,%g] with u(0)=0.\n',poincare_constant,p,L)
fprintf(' The exact value is 2*L/pi_p = %.6g, also for u(0)=u(%g)=0 on [0,%g].\n',2*L/pi_p,2*L,2*L)
