% This document illustrates how distributed polynomials can be declared
% and manipulated in PIESOS, as in Chapter 3 of the PIESOS manual.
% The script declares the distributed state variables x(s1) and y(s1,s2)
% as 'polyopvar' objects, computes the distributed monomials x o y and
% x^{o2} using otimes and opower, and vectors of distributed monomials
% using dmonomials. It then declares functional PI operators ('intop'),
% tensor-PI operators ('tensopvar') and block operators ('tensopmat'),
% composes these with the monomials to obtain distributed polynomials,
% and constructs distributed polynomials using standard operations.
% Lines without a semicolon print the corresponding results.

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

%% 3.1 Declaring Distributed State Variables
% Declare state variables x1(s1,s2) and x2(s1), with s1,s2 in [0,1]
polyopvar x1(s1,s2) x2(s1)

% Declare a state variable x(s) on s in [-1,1]
pvar s
x = polyopvar('x',s,[-1,1]);

% Running example: state variables x(s1) and y(s1,s2) on [0,1]^2
polyopvar x(s1) y(s1,s2)
xy = [x;y]
xy.varname


%% 3.2 Distributed Monomials
% Tensor product (x o y)(s1_1,s1_2,s2) = x(s1_1)*y(s1_2,s2)
z = otimes(x,y)
z.vars.out
full(z.depmat.out)

% Tensor power x^{o2}(s1_1,s1_2) = x(s1_1)*x(s1_2)
xx = opower(x,2)

% Vectors of distributed monomials of degree 1 and 2
Z1 = dmonomials(x,[1;2]);
Z2 = dmonomials([x;y],[1;2]);
full(Z2.Z)


%% 3.3.1 Functional PI Operators: intop
% K1*(x o x) = int_0^1 x(s1)^2 ds1
% K2*(x o x) = int_0^1 int_0^{s1_1} (1+s1_1*s1_2) x(s1_1)x(s1_2) ds1_2 ds1_1
pvar s1_dum1 s1_dum2
K1op = intop({1},{[0,3,1,1]},{'s1'},[0,1]);
K2op = intop({1+s1_dum1*s1_dum2},{[0,3,0,1]},{'s1'},[0,1]);


%% 3.3.2 Tensor-PI Operators: tensopvar
Iop = int2sopvar(1,{'s1'},[0,1],[s1,s1]);   % (I*x)(s1) = x(s1)
Aop = int2sopvar(1,{'s1'},[0,1],[0,s1]);    % (A*x)(s1) = int_0^s1 x(t)dt

% R*(x o x) = [int_0^s1 x(th) dth]^2
Rop = otimes(Aop,Aop,1);
% K*(x o x) = int_0^1 x(s1) int_0^s1 x(th) dth ds1
Kop = int(otimes(Iop,Aop,1));


%% 3.3.3 Block Operators: tensopmat
% C*[x; x o x] = x + (A.A)(x o x)
Cop = tensopmat({Iop,Rop})


%% 3.4 Distributed Polynomials: polyopvar
% P(x)(s1) = x(s1) + [int_0^s1 x(th) dth]^2
P = Cop*Z1

% p(x,y)(s1,s2) = x(s1)*y(s1,s2)
p = x.*y;
p.varname
full(p.Z)
full(p.depmat.out)

% V(x) = <x,x> = int_0^1 x(s1)^2 ds1
V = x'*x;
V.varname
full(V.Z)
V.vars.out


%% 3.5 Operations on Distributed Polynomials
% F(x,y)(s1,s2) = (1-s1^2)*x(s1) + x(s1)^2*y(s1,s2)
% V(x,y) = int_0^1 x(s1)^2 ds1 + int_0^1 int_0^1 s2*y(s1,s2)^2 ds2 ds1
polyopvar x(s1) y(s1,s2)
F = (1-s1^2)*x + (x.^2).*y;
V = x'*x + y'*(s2*y);
