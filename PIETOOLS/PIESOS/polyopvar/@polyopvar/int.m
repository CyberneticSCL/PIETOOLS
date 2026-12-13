function F = int(P,varargin)
% F = INT(P,VARS,DOM) returns the integral of the distributed polynomial P
% over all its output variables, the functional
%   F(x) = int_{Omega} P(x)(s) ds,
% where Omega is the output domain of P, e.g. int(u^4,s,[0,1]) for a
% state u(s) on [0,1].
% F = INT(P) integrates over the output variables of P.
%
% INPUTS
% - P:      m x 1 'polyopvar' object, not an adjoint;
% - vars:   (optional) 1 x N 'cellstr', char or 'polynomial' (pvar)
%           array, the variables of integration. Defaults to the output
%           spatial variables that P depends on;
% - dom:    (optional) N x 2 'double' array, the interval over which to
%           integrate with respect to each of the variable in VARS. Must 
%           be given if VARS has other variables.
%           Defaults to the domains of the output variables;
%
% OUTPUTS
% - F:      m x 1 'polyopvar' object without output variables, the
%           integral of each row of P;
%
% NOTES
% - Partial integrals are not supported: VARS must include each output
%   variable that P depends on, integrated over its full domain.
% - Every copy of a variable is integrated over, so that for a row-block
%   with d copies of s in [a,b] is integrated over [a,b]^d.
% - A row-block constant in a variable of VARS, e.g. x0 in R or a
%   functional, is multiplied by the length b-a of its interval.
% - The coefficients P.C are integrated; the monomials are unchanged.

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - int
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
% DJ, 12/05/2026: Initial coding;

if ~isa(P,'polyopvar')
    error("First argument must be of type 'polyopvar'.")
elseif P.is_adjoint
    % An adjoint U'*W is a functional only through the product with a
    % later factor
    error("The integral of an adjoint 'polyopvar' object (u') is not supported.")
end
if ~P.chkval
    P = initialize(P);
end

% Integrate the operators acting on the monomials; the monomials are
% unchanged. The output space of F, without variables, is set by the
% assignment of F.C
F = P;
F.C = int(P.C,varargin{:});

end
