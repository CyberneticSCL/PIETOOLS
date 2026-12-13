% PIESOS_DEMO6_max_cut.m
%
% This document illustrates how PIESOS can be used to bound the maximum of
% a quadratic functional over functions that take only the values -1 and
% 1, a continuous analogue of the MAX CUT problem. Specifically, consider
% infinitely many nodes s in [0,1], and let -k(s,t) be the weight of the
% edge between nodes s and t. We assign to each node a value x(s) in
% {-1,1}, partitioning the domain [0,1] into the sets
%   S_{-}:={s in [0,1] | x(s)=-1}   and   S_{+}:={s in [0,1] | x(s)=1}.
% Then, we look for the choice of x that maximizes the total weight cut(x)
% of the edges between S_{-} and S_{+},
%   cut(x) := -int_{S_{-}} int_{S_{+}} k(s,t) dt ds
%           = 0.25*(<x, K*x> - int_0^1 int_0^1 k(s,t) dt ds),
% where (K*x)(s) = int_0^1 k(s,t)*x(t) dt. Maximizing the cut thus amounts
% to maximizing <x, K*x>, i.e. finding the smallest gam such that
%   <x, K*x> <= gam     for all x satisfying x(s)^2=1 on [0,1].
%
% To solve this problem, we introduce a (distributed polynomial) slack 
% variable M(w,x) which is linear in w, so that M(x^2-1,x)=0 whenever 
% x^2=1. We look for such a distributed polynomial M such that
%   gam - <x,K*x> + M(x^2-1, x)     is distributed SOS in x,
% while minimizing the value of gam. We define M in terms of monomials w(s)
% and (w o x o x)(s1,s2,s3) = w(s1)*x(s2)*x(s3).
%
% For this demo, we consider
%   k(s,t) = phi1(s)*phi1(t) + phi2(s)*phi2(t),
%   phi1(s) = 8*s^2-8*s+1,      phi2(s) = 10*s*(1-s)*(2*s-1),
% so that <x,K*x> = (int phi1*x)^2 + (int phi2*x)^2. For x(s) in {-1,1},
%   max <x,K*x> = max_theta (int_0^1 |cos(theta)*phi1(s)+sin(theta)*phi2(s)| ds)^2
%               = (int_0^1 |phi2(s)| ds)^2 = 25/64,
% attained at theta = pi/2 (found by a numerical search), for
% x = sign(2*s-1).

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - PIESOS_DEMO6_max_cut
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
% DJ, 12/10/2026: Initial coding;

clc; clear;
echo on

% =============================================
% === Declare the operator

% % The spatial variable s on [0,1], and its dummy variable s_dum
pvar s s_dum
dom = [0,1];

% % The integral operator K, with kernel k(s,t) = phi1(s)*phi1(t) + phi2(s)*phi2(t)
phi1 = 8*s^2-8*s+1;
phi2 = 10*s*(1-s)*(2*s-1);
K = int2sopvar(phi1*subs(phi1,s,s_dum) + phi2*subs(phi2,s,s_dum),{'s'},dom);

% % The distributed variable x, and w, the first argument of M(w,x), to be
% % replaced by x^2-1
x = polyopvar('x',s,dom);
w = polyopvar('w',s,dom);


% =============================================
% === Declare and solve the program

% % Initialize the program, with gam as decision variable, and minimize gam
dpvar gam
prog = piesos_program([x;w],gam);
prog = piesos_setobj(prog,gam);

% % Declare M(w,x) as a functional acting on the distributed monomials
% % w(s1) and w(s1)*x(s2)*x(s3), with all integrals (including s1=s2,
% % s1=s3, s2=s3), and kernels of degree 4 and 6, respectively.
Zw = [w; otimes(otimes(w,x),x)];
M_opts.degs = [4;6];
[prog,M] = piesos_polyvar(prog,Zw,M_opts);

% % Enforce gam - <x,K*x> + M(x^2-1,x) >= 0 as a distributed SOS constraint.
% % The kernels of the SOS basis have total degree 3 in the dummy variables
% % ('in'), and the SOS matrix degree 3 in s ('out'), but degree 2 in the
% % second copy of s for the products x(s1)*x(s2).
F = gam - x'*(K*x) + subs(M,w,x.^2-1);
ineq_opts.degs = struct('in',3,'out',[3;2]);
prog = piesos_ineq(prog,F,ineq_opts);

% % Solve and retrieve the solution
sol_opts.simplify = true;       % simplify SDP before solving
prog_sol = piesos_solve(prog,sol_opts);
gam_val = double(piesos_getsol(prog_sol,gam));

echo off

fprintf('\n <x,K*x> <= %.6g was verified for all x(s) in {-1,1}.\n',gam_val)
fprintf(' The exact maximum is 25/64 = %.6g, attained for x = sign(2*s-1).\n',25/64)
