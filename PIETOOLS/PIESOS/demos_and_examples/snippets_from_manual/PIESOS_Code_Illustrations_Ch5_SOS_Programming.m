% This document illustrates how distributed SOS programs can be declared
% and solved in PIESOS, as in Chapter 5 of the PIESOS manual.
% The script tests stability of the Fisher equation
%   u_{t} = u_{ss} + r*u + u^2,     u(t,0) = u(t,1) = 0,
% with r=9, on the ball ||u|| <= R of radius R=0.5, searching for a
% Lyapunov functional V(u) = <u,P*u> + eppos*||u||^2 such that
%   eppos*||u||^2 <= V(u) <= gam*||u||^2,
%   dV(u) <= 0 whenever ||u|| <= R,
% minimizing gam. It also illustrates the function monopmat, and the
% declaration of the same Lyapunov functional using piesos_LF.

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
% DJ, 12/01/2026: Initial coding;

clear; clc;

%% Declare the PDE, and convert to a PIE
clear stateNameGenerator
pvar t s
r = 9;          R = 0.5;
u = pde_var(s,[0,1]);
PDE = [diff(u,t)==diff(u,s,2)+r*u+u^2;
       subs(u,s,0)==0;
       subs(u,s,1)==0];
PIE = convert(PDE,'silent');
x = PIE.x;      T = PIE.T;      f = PIE.f;


%% 5.1 Initializing a Distributed SOS Program
dpvar gam
prog = piesos_program(x,gam);


%% 5.2.2 Monomial basis operator, see eq. (5.3), with d=3
degs.in = 3;     degs.out = 0;
Zop = monopmat(dmonomials(x,1),degs);


%% 5.2.3 Declaring the Lyapunov functional using piesos_sosvar
% PDE state u as a state variable, named as in the PIE
u = polyopvar(u,PIE);

% V(u) = <u,P*u> + eppos*<u,u>, with P(s) >= 0 of degree 6
Popts.degs = 3;
Popts.exclude = [0;1;1];      % multiplier operator only
[prog,V0] = piesos_sosvar(prog,u,Popts);
eppos = 1;
Vu = V0 + eppos*(u'*u);


%% 5.3 Computing the derivative along solutions of the PIE
% dV in terms of x, and V in terms of x by substituting u = T*x
dV = Liediff(Vu,PIE);
Tx = T*x;
V = subs(Vu,u,Tx);


%% 5.4 Imposing constraints
% V(u) <= gam*||u||^2
W1_opts.degs = 3;
W1_opts.exclude = [1;0;0];      % integral operators only
W1_opts.psatz = 1;
prog = piesos_ineq(prog,gam*(Tx'*Tx)-V,W1_opts);

% -dV - lam*g >= 0, with g = R^2-||u||^2 and lam >= 0
g = R^2 - Tx'*Tx;
lam_opts.degs = 3;
lam_opts.exclude = [1;0;0];
[prog,lam] = piesos_sosvar(prog,dmonomials(x,1),lam_opts);
W2_opts.degs = 4;
W2_opts.exclude = [1;0;0];
W2_opts.psatz = 1;
prog = piesos_ineq(prog,-dV-lam*g,W2_opts);


%% 5.5 Setting an objective function
prog = piesos_setobj(prog,gam);


%% 5.6 Solving the distributed SOS program
sol_opts.simplify = true;
prog_sol = piesos_solve(prog,sol_opts);
info = prog_sol.solinfo.info;
is_feasible = ~info.pinf && ~info.dinf && info.numerr<2 ...
                && info.relres<1e-4


%% 5.7 Extracting the solution
gam_sol = double(piesos_getsol(prog_sol,gam));
Vu_sol = piesos_getsol(prog_sol,Vu);
if is_feasible
    fprintf('\n Solutions starting in the ball of radius %g remain in the ball of radius %g.\n', ...
        R*sqrt(eppos/gam_sol),R)
end


%% 5.8 Declaring the Lyapunov functional using piesos_LF
% Same functional and derivative, now directly in terms of the PIE state x,
% declared in a new program
prog2 = piesos_program(x,gam);
Popts.degs = 3;
Popts.exclude = [0;1;1];      % multiplier operator only
Popts.pos = true;             % P >= 0
[prog2,V2,dV2] = piesos_LF(prog2,PIE,'pde',1,Popts);
V2 = V2 + eppos*(Tx'*Tx);
dV2 = dV2 + 2*eppos*(Tx'*f);
