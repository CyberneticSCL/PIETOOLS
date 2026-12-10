function sz = size_dims(A,dims)
% SZ = SIZE_DIMS(A,DIMS) returns the lengths of the array A along the
% dimensions DIMS, as size(A,DIMS) does, also for an empty DIMS.
%
% INPUTS
% - A:      array or object of any class (an overloaded 'size' is used);
% - dims:   1 x n row of positive integers, the dimensions, possibly
%           empty, e.g. 1:N for an operator in N = 0 variables;
%
% OUTPUTS
% - sz:     1 x n row, the lengths of A along dims; 1 x 0 if dims is
%           empty;
%
% NOTES
% - Before R2023a, size(A,dims) errors for an empty dims ("Dimension
%   argument must be a positive integer scalar or a vector of positive
%   integers."); from R2023a it returns a 1 x 0 row, as this function
%   does.

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - size_dims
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

if isempty(dims)
    sz = zeros(1,0);
else
    sz = size(A,dims);
end

end
