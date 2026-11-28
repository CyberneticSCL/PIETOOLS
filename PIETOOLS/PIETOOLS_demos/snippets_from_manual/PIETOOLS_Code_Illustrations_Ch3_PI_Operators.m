% This document illustrates how PIETOOLS can be used to declare PI
% operators in 1D and ND, acting on coupled finite- and
% infinite-dimensional vectors.
% The script declares, as 'opvar' objects, the 3-PI operators A and B and
% the 4-PI operator C on intervals, the 2D PI operators D and E on
% rectangles, and the PI operator F, whose blocks map between R, L2[x]
% and L2[x,y]. Each operator is extracted (get_op) from the PDE terms that
% it produces when applied to PDE variables. It also illustrates the
% functions eye_opvar, mat2opvar, zeros_opvar, int2opvar and pi4_opvar.
% Lines without a semicolon print the operators A through F.

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - Code Illustrations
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
% DJ, 12/30/2024: Initial coding;
% DJ, MMP, 11/28/2026: Changes since PIETOOLS 2025: the operators, in any
%   number of spatial variables, are 'opvar' objects, each extracted with
%   get_op from the PDE terms that it produces when applied to PDE
%   variables; the 2D sections are replaced by ND sections and renumbered;
%   added the output space of get_op (3.1.2), the functions eye_opvar,
%   mat2opvar, zeros_opvar and int2opvar (3.3), and pi4_opvar at the end;
%   help text and comments revised.

% Clear the workspace
clear
clear stateNameGenerator

%% 3.1.1 Declaring 3-PI Operators

% Declare an opvar object representing the 3-PI operator
% A: L2^2[-1,1] --> L2^2[-1,1] defined by
%   (A*v)(s) = [int_{-1}^{s} v1(th) + 2*v2(th) dth]
%              [int_{-1}^{s} 3*v1(th) + 4*v2(th) dth]
% for v=(v1,v2) in L2^2[-1,1]
% The operator is applied to a PDE variable v in L2^2[-1,1], and extracted
% from the resulting terms with "get_op"; v(s_dum) is v evaluated at the
% dummy variable of integration s_dum
pvar s s_dum
v = pde_var(2,s,[-1,1]);
A = get_op(int([1,2; 3,4]*v(s_dum),s_dum,[-1,s]))

% Declare an opvar object representing the 3-PI operator
% B: L2[0,1] --> L2^2[0,1] defined by
%   (B*v)(s) = [v(s)    ] + int_{0}^{s} [2s v(th)    ] dth
%              [s^2 v(s)]               [s(s-th)v(th)]
%                               + int_{s}^{1} [3th v(th)       ] dth
%                                             [3/4 (s^2-s)v(th)]
% for v in L2[0,1].
pvar s s_dum
R0 = [1; s^2];
R1 = [2*s; s*(s-s_dum)];
R2 = [3*s_dum; (3/4)*(s^2-s)];
v = pde_var(s,[0,1]);
B = get_op(R0*v + int(R1*v(s_dum),s_dum,[0,s]) + int(R2*v(s_dum),s_dum,[s,1]))


%% 3.1.2 Declaring 4-PI Operators

% Declare an opvar object representing the 4-PI operator
% C: R^2 x L2[0,3] --> R x L2^2[0,3], defined by
%   (C*v)(s) = [-v0_1 +2*v0_2 +int_{0}^{3}(3-s^2)*v1(s)ds                              ]
%              [-s*v0_2 +v1(s) +int_{0}^{s}(s-th)*v1(th)dth +int_{s}^{3}s*v1(th)dth    ]
%              [s*v0_1 +s^3*v1(s) +int_{0}^{s}th*v1(th)dth +int_{s}^{3}(th-s)*v1(th)dth]
% for v=(v0_1,v0_2,v1) in R^2 x L2[0,3].
P = [-1,2];
Q1 = (3-s^2);
Q2 = [0,-s; s,0];
R0 = [1; s^3]; R1 = [s-s_dum; s_dum]; R2 = [s; s_dum-s];   % dummy variable s_dum
% v = (v0,v1), with v0 in R^2 and v1 in L2[0,3]; the first row of terms is
% the output in R, the second that in L2^2[0,3]
v0 = pde_var(2);     v1 = pde_var(s,[0,3]);
C = get_op([P*v0 + int(Q1*v1,s,[0,3]);
            Q2*v0 + R0*v1 + int(R1*v1(s_dum),s_dum,[0,s]) + int(R2*v1(s_dum),s_dum,[s,3])])

% get_op determines the output space from the variables on which the terms
% depend, with default domain [0,1]:
%   Q1: R --> L2[0,1],     (Q1*x)(s) = s*x,
%   Q2: L2[0,3] --> R,     Q2*v = int_{0}^{3} v(s) ds.
x = pde_var();       v = pde_var(s,[0,3]);
Q1 = get_op(s*x);    Q2 = get_op(int(v,s,[0,3]));
% The output space can also be set by passing a variable on that space as
% second argument:
%   Q1: R --> L2[0,3],         (Q1*x)(s) = s*x,
%   Q2: L2[0,3] --> L2[0,3],   (Q2*v)(s) = int_{0}^{3} v(th) dth.
Q1 = get_op(s*x,v);  Q2 = get_op(int(v,s,[0,3]),v);


%% 3.2.1 Declaring PI Operators on a Single Function Space

% Declare an opvar object representing the 2D PI operator
% D: L2^2[[0,1]x[1,2]] --> L2^2[[0,1]x[1,2]] defined by
%   D*v(x,y) = int_{0}^{x} int_{y}^{2} [x^2*v1(th,nu) +x*nu*v2(th,nu)] dnu dth
%                                      [th*y*v1(th,nu) +y^2*v2(th,nu)]
% for v = (v1,v2) in L2^2[[0,1]x[1,2]]
pvar s1 s2 s1_dum s2_dum
K = [s1^2, s1*s2_dum; s1_dum*s2, s2^2];
v = pde_var(2,[s1;s2],[0,1; 1,2]);
D = get_op(int(K*v(s1_dum,s2_dum),[s1_dum;s2_dum],[0,s1; s2,2]))

% Declare an opvar object representing the 2D PI operator
% E: L2[[0,1]x[-1,1]] --> L2[[0,1]x[-1,1]] defined by
%   E*v(x,y) = x^2*y^2*v(x,y) +int_{-1}^{y}x*(y-nu)*v(x,nu) dnu
%               +int_{x}^{1}(x-th)*y*v(th,y)dth
%                   +int_{x}^{1}int_{-1}^{y}(x-th)*(y-nu)*v(th,nu) dnu dth
% for v in L2[[0,1]x[-1,1]]
pvar s1 s2 s1_dum s2_dum
N1 = s1^2 * s2^2;      N2 = s1*(s2-s2_dum);
N3 = (s1-s1_dum)*s2;   N4 = (s1-s1_dum)*(s2-s2_dum);
v = pde_var([s1;s2],[0,1; -1,1]);
E = get_op(N1*v + int(N2*v(s1,s2_dum),s2_dum,[-1,s2]) ...
             + int(N3*v(s1_dum,s2),s1_dum,[s1,1]) ...
               + int(N4*v(s1_dum,s2_dum),[s1_dum;s2_dum],[s1,1; -1,s2]))


%% 3.2.2 Declaring PI Operators on Coupled Function Spaces
% Declare an opvar object representing the 2D PI operator
% F: R x L2[0,2] x L2[[0,2]x[2,3]] --> L2^2[0,2] x L2[[0,2]x[2,3]] defined by
%   F*v(x,y)
%   = [v0 +x*v1(x) +int_{x}^{2}v1(th) dth +int_{0}^{x}int_{2}^{3}y*v(th,y) dy dth]
%     [x*v0 +x^2*v1(x) +int_{x}^{2}(th-x)*v1(th)dth +int_{0}^{x}int_{2}^{3}y^2(x-th)*v(th,y) dy dth]
%     [y^2*v1(x) +int_{0}^{x}y*v1(th)dth +int_{0}^{x}int_{2}^{y}th*nu*v2(th,nu) dth dnu]
% for v=(v0,v1,v2) in R x L2[0,2] x L2[[0,2]x[2,3]]
pvar x y x_dum y_dum
Rx0 = [1; x];
Rxx_0 = [x; x^2]; Rxx_2 = [1; x_dum-x];
Rx2_1 = [y; y^2 * (x-x_dum)];
R2x_0 = y^2; R2x_1 = y;
R22_11 = x_dum*y_dum;
% v = (v0,v1,v2); the first row of terms is the output in L2^2[0,2], the
% second that in L2[[0,2]x[2,3]]; the kernel Rx2_1 is integrated over y
v0 = pde_var(1);  v1 = pde_var(x,[0,2]);  v2 = pde_var([x;y],[0,2; 2,3]);
F = get_op([Rx0*v0 + Rxx_0*v1 + int(Rxx_2*v1(x_dum),x_dum,[x,2]) ...
                + int(Rx2_1*v2(x_dum,y),[x_dum;y],[0,x; 2,3]);
            R2x_0*v1 + int(R2x_1*v1(x_dum),x_dum,[0,x]) ...
                + int(R22_11*v2(x_dum,y_dum),[x_dum;y_dum],[0,x; 2,y])])


%% 3.3 Other Functions for Declaring PI Operators
% Identity operators on the output spaces of A, B and C:
%   I_A on L2^2[-1,1],   I_B on L2^2[0,1],   I_C on R x L2^2[0,3]
I_A = eye_opvar(A);
I_B = eye_opvar(B);
I_C = eye_opvar(C);
% Identity on the input space of B, L2[0,1]
I_Bin = eye_opvar(B');

% The identity on R x L2^2[0,3], declared from the number of components
% in each space, the spatial variables of each space ({} for R), and the
% domain; equal to I_C
I_C2 = eye_opvar([1;2],{{},{'s'}},[0,3]);

% A matrix-defined operator M and a zero operator Z, both mapping
% R^2 x L2[0,3] --> R x L2^2[0,3], the same spaces as C:
%   (M*v)(s) = [ [-1,2]*v0 + int_{0}^{3} 3*v1(s) ds  ]
%              [ [0,-1; 1,0]*v0 + [1; 0]*v1(s)       ]
dims.out = [1;2];       dims.in = [2;1];
spaces = {{},{'s'}};
M = mat2opvar([-1,2,3; 0,-1,1; 1,0,0],dims,spaces,[0,3]);
Z = zeros_opvar(dims,spaces,[0,3]);
CZ = C + Z;     CM = C + M;

% Integral operators from their kernels: A_alt equal to A, and
%   (C_R1*v)(s) = int_{0}^{s} R1(s,s_dum) v(s_dum) ds_dum,  L2[0,3] --> L2^2[0,3]
A_alt = int2opvar([1,2; 3,4],{'s'},[-1,1],[-1,s]);
C_R1 = int2opvar(R1,{'s'},[0,3],[0,s]);

% The 4-PI operator C, declared from its parameters
% P, Q1, Q2, R0, R1, R2, with dimensions [m0,n0; m1,n1] = [1,2; 2,1]
pvar s s_dum
P = [-1,2];           Q1 = 3-s^2;               Q2 = [0,-s; s,0];
R0 = [1; s^3];        R1 = [s-s_dum; s_dum];     R2 = [s; s_dum-s];
C_alt = pi4_opvar(P,Q1,Q2,{R0,R1,R2},[1,2;2,1],s,s_dum,[0,3]);