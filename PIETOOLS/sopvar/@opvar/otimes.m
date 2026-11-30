function C = otimes(A,B,otype)
% C = OTIMES(A,B,OTYPE) returns the tensor product of the PI operators A
% and B as a 'tensopmat' object, so that, for the default OTYPE=[1,2],
%   (C*(x o y))(s) = (A*x)(s).*(B*y)(s).
%
% INPUTS
% - A:      'opvar' object, from L2^{p_1}[s^1] x ... x L2^{p_N}[s^N] to
%           L2^{q_1}[t^1] x ... x L2^{q_M}[t^M], or 'sopvar' object, or
%           scalar 'double';
% - B:      'opvar' object, or 'sopvar' object, or scalar 'double'; if A
%           is an 'opvar', also a 'tensopmat' or 'tensopvar' object;
% - otype:  (optional) 1 x 2 array of values 1 or 2 indicating what type of
%           product is taken along the row (otype(1)) and column
%           (otype(2)) dimensions, 1 for a pointwise and 2 for a Kronecker
%           product. Defaults to [1,2]; a scalar specifies otype(1), with
%           otype(2)=2.
%               If otype(1)=1, A and B must have the same output spaces,
%               and output space i of C is the pointwise product
%               (A*x)_i(s).*(B*y)_i(s). If otype(1)=2, C has an output
%               space for each pair (i,k) of output spaces of A and B,
%               (A*x)_i(s1) o (B*y)_k(s2), with a copy of each shared
%               output variable for each factor. Likewise, otype(2)
%               specifies the product along the input spaces, requiring
%               the same input spaces if otype(2)=1;
%
% OUTPUTS
% - C:      'tensopmat' object representing the tensor product of A and B,
%           with a row-block for each output space and a column-block for
%           each input space of the product, also if A or B is a scalar;
%
% NOTES
% - Spaces of dimension 0 are left out of the blocks of C.
% - If A or B is a scalar c, C = c times the other operator, for any otype.
%   If A or B has no space of nonzero dimension, C = [] is returned.
% - Every block of an 'opvar' acts on its input space, also a 1 x 1 block
%   between spaces without variables (R -> R), so the product keeps a
%   factor for each block, including those of a 'tensopmat' argument.
% - A 'tensopvar' or 'intop' first argument with an 'opvar' second
%   argument is not supported.

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - otimes (opvar)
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
%
% DJ, 11/29/2026: Initial coding;

% Check the number of inputs; by default, take a pointwise product along
% the rows and a Kronecker product along the columns
narginchk(2,3)
if nargin<3
    otype = [1,2];
end

% Express each 'opvar' argument as a 'tensopmat', with a block for each
% pair of a nonzero output and input space. The call below dispatches to
% the 'tensopmat' method, which also converts a 'sopvar' and handles a
% scalar ('tensopmat' is superior to both).
if isa(A,'opvar')
    A = opvar2tensopmat(A);
end
if isa(B,'opvar')
    B = opvar2tensopmat(B);
end
% An operator without a nonzero output or input space converts to [], for
% which the 'tensopmat' method has no case
if (isa(A,'double') && isempty(A)) || (isa(B,'double') && isempty(B))
    C = [];
    return
end

% Take the tensor product, keeping a factor for each block: a 1 x 1 block
% on R acts on a state here, not a constant (degree-0 monomial) as the
% 'tensopmat' method otherwise assumes
C = otimes(A,B,otype,true);

end
