% DEMO2_volterra_operator_norm.m
%
% This document illustrates how an upper bound on the norm of the Volterra 
% integral operator can be computed in PIETOOLS.
% Volterra integral operator
%   (T*x)(s) = int(x(r),dr,a,s),          s in [a,b]
% Optimization Problem (LPI)
% min   γ,
% s.t   T'*T ≤ γ
%
% The script extracts T from the term int_a^s x(r) dr of a PDE variable x
% on [a,b] = [0,1], solves the LPI, and prints the bound sqrt(gam) next to
% the exact norm 2/pi. Workspace: T, the solved program prob,
% operator_norm. ECHO ON prints each line as it runs.
%
% This example is also included in the paper (page 5, Demonstration 2)
% link: https://arxiv.org/pdf/1910.01338.pdf

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - DEMO2
%
% Copyright (C)2024  PIETOOLS Team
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
% MP, SS, DJ, 2022: Initial coding;
% DJ, 10/20/2024: Update to use new LPI programming functions;
% DJ, 11/19/2024: Simplify demo (remove lines of code where possible);
% DJ, MMP, 12/11/2026: Changes since PIETOOLS 2025: the Volterra operator T
%   is extracted by get_op from the term int(x(s1_dum),s1_dum,[a,s1]) of a
%   PDE variable x on [a,b], in place of an opvar Top with R1 = 1; the LPI
%   program is declared on [s1,s1_dum] and [a,b], and lpi_ineq takes its
%   default options, in place of opts.psatz = 1; help text revised.

% Clear the workspace; print each line as it runs
clc; clear; clear stateNameGenerator;
echo on

% =============================================
% === Declare the operators of interest

% % Define Volterra operator
% %  (T*x)(s) = int_{a}^{s} x(r) dr    s in [a,b]
a=0;    b=1; 
% The operator is applied to a PDE variable x in L2[a,b], and extracted     % DJ, MMP, 12/11/2026
% from the resulting term with "get_op".
pvar s1 s1_dum                                                              % DJ, MMP, 12/11/2026
x = pde_var(s1,[a,b]);
T = get_op(int(x(s1_dum),s1_dum,[a,s1]));

% =============================================
% === Declare the LPI

% % Initialize LPI program
prob = lpiprogram([s1,s1_dum],[a,b]);                                       % DJ, MMP, 12/11/2026

% % Declare decision variables:
% %   gam \in \R
[prob,gam] = lpidecvar(prob,'gam');

% % Set inequality constraints
% %   T'*T-gam <= 0
prob = lpi_ineq(prob,gam-T'*T);           % lpi_ineq(prob,Q) enforces Q>=0  % DJ, MMP, 12/11/2026

% % Set objective function:
% %   min gam
prob = lpisetobj(prob, gam);

% % Solve LPI and retrieve solution
prob = lpisolve(prob);
operator_norm = sqrt(double(lpigetsol(prob,gam)));                          % DJ, MMP, 12/11/2026


echo off

fprintf(['\n If successful, ',num2str(operator_norm),' is an upper bound on the norm of the Volterra integral operator.\n'])
fprintf([' The exact operator norm of the Volterra integral operator is 2/pi=',num2str(2/pi),'.\n']);