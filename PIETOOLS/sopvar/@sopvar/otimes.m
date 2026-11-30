function C = otimes(A,B,otype)
% C = OTIMES(A,B,OTYPE) returns the tensor product of the PI operators A
% and B as a 'tensopvar' object, so that, for the default OTYPE=[1,2],
%   (C*(x o y))(s) = (A*x)(s).*(B*y)(s).
%
% INPUTS
% - A:      m1 x n1 'sopvar' object, or scalar 'double';
% - B:      m2 x n2 'sopvar' object, or scalar 'double';
% - otype:  (optional) 1 x 2 array of values 1 or 2 indicating what type of
%           product is taken along the row (otype(1)) and column
%           (otype(2)) dimensions, 1 for a pointwise and 2 for a Kronecker
%           product. Defaults to [1,2]; a scalar specifies otype(1), with
%           otype(2)=2.
%               If otype(1)=1, then m1=m2 is required, and a shared output
%               variable is shared in the product, (C*v^2)(s) =
%               (A*v)(s)*(B*v)(s). If otype(1)=2, a shared output variable
%               gets a copy for each factor, (C*v^2)(s1,s2) =
%               (A*v)(s1)*(B*v)(s2). Likewise, otype(2) specifies the
%               product along the column dimension, for the input
%               variables, requiring n1=n2 if otype(2)=1;
%
% OUTPUTS
% - C:      'tensopvar' object representing the tensor product of A and B,
%           also if A or B is a scalar;
%
% NOTES
% - If A or B is a scalar c, C = c times the other operator, for any otype.
%   If A or B has size 0 x 0, C = zeros(0,0) is returned.
%
% For support, contact M. Peet, Arizona State University at mpeet@asu.edu

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - otimes (sopvar)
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
% DJ, 11/29/2026: Initial coding;

% Check the number of inputs
narginchk(2,3)

% Express each 'sopvar' argument as a single-factor tensor-PI operator.
% Every one must be converted: 'tensopvar' is superior to 'sopvar', so the
% call below then dispatches to the 'tensopvar' method, not to this one.
if isa(A,'sopvar')
    A = sopvar2tensopvar(A);
end
if isa(B,'sopvar')
    B = sopvar2tensopvar(B);
end

% Take the tensor product of the tensor-PI operators, with the default
% type of product if OTYPE is not specified
if nargin<3
    C = otimes(A,B);
else
    C = otimes(A,B,otype);
end

end
