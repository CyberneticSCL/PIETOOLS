% PIESOS_DEMO5_operator_copositivity.m
%
% This document illustrates how PIESOS can be used to verify copositivity
% of an operator. An operator P on L_2[0,1] is copositive if
%   <x, P*x> >= 0     for all x in L_2[0,1] with x(s) >= 0,
% a weaker condition than positive semidefiniteness (P >= 0). To verify
% copositivity, we test for existence of a distributed SOS polynomial G(x)
% such that
%   <y^2, P*y^2> - G(y^2)   is distributed SOS in y
% Then, for any x>=0, letting y=sqrt(x), we have
%   <x, P*x> = <y^2, P*y^2> >= G(y^2) >= 0
% establishing copositivity.
%
% For this demo, we consider P = c*I - K, with
%   (K*x)(s) = int_0^1 phi(s)*phi(t)*x(t) dt,     phi(s) = 2*s-1,
% and find the smallest c for which P >= 0, and for which P is copositive.
% Since <x,K*x> = (int_0^1 phi(s)*x(s) ds)^2, P >= 0 if and only if
%   c >= ||phi||^2 = 1/3. 
% For x >= 0, 
%   int phi*x <= int phi_+*x,   with phi_+ = max(phi,0), 
% so that P is copositive if and only if 
%   c >= ||phi_+||^2 = 1/6
% (by Cauchy-Schwarz, with equality for x = phi_+). For 1/6 <= c < 1/3, P
% is copositive but not positive semidefinite.

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - PIESOS_DEMO5_operator_copositivity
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
% DJ, 12/09/2026: Initial coding;

clc; clear;
echo on

% =============================================
% === Declare the operator

% % The spatial variable s on [0,1], and its dummy variable s_dum
pvar s s_dum
dom = [0,1];

% % The integral operator K, (K*x)(s) = int_0^1 phi(s)*phi(t)*x(t) dt
K = int2sopvar((2*s-1)*(2*s_dum-1),{'s'},dom);

% % The distributed variables x, the argument of P, and y, with x = y^2
x = polyopvar('x',s,dom);
y = polyopvar('y',s,dom);

sol_opts.simplify = true;       % simplify SDP before solving


% =============================================
% === Test 1: P = c*I - K >= 0, i.e. <x,P*x> >= 0 for all x

% % Initialize the program, with c as decision variable, and minimize c
dpvar c
prog = piesos_program(x,c);
prog = piesos_setobj(prog,c);

% % Enforce <x,P*x> >= 0 as a distributed SOS constraint, with monomials
% % of degree 1 in the kernels of its basis, to represent phi(t)
psd_opts.degs = 1;
prog = piesos_ineq(prog,c*(x'*x)-x'*(K*x),psd_opts);

% % Solve and retrieve the solution
prog_sol = piesos_solve(prog,sol_opts);
c_psd = double(piesos_getsol(prog_sol,c));


% =============================================
% === Test 2: P = c*I - K copositive, i.e. <x,P*x> >= 0 for all x >= 0

% % Initialize the program, in both x and y
prog = piesos_program([x;y],c);
prog = piesos_setobj(prog,c);

% % Declare G(x) = <x,A*x>, a distributed SOS in x, so that A >= 0
% %   degs:   degree of the monomials used to parameterize A;
% %   psatz:  allow multipliers s and 1-s in the parameterization of A
G_opts.degs = 4;
G_opts.psatz = 1;
[prog,G] = piesos_sosvar(prog,x,G_opts);

% % Enforce <y^2,(P-A)*y^2> >= 0 as a distributed SOS constraint in y
F = subs(c*(x'*x)-x'*(K*x)-G,x,y.^2);
cop_opts.degs = 4;
cop_opts.psatz = 1;
prog = piesos_ineq(prog,F,cop_opts);

% % Solve and retrieve the solution
prog_sol = piesos_solve(prog,sol_opts);
c_cop = double(piesos_getsol(prog_sol,c));

echo off

fprintf('\n P = c*I - K is positive semidefinite for c >= %.6g (exact: 1/3 = %.6g).\n',c_psd,1/3)
fprintf(' P = c*I - K is copositive for c >= %.6g (exact: 1/6 = %.6g).\n',c_cop,1/6)
fprintf(' For c between these values, P is copositive, but not positive semidefinite.\n')
