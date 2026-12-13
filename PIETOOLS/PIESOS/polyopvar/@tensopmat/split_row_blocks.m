function Cop = split_row_blocks(Cop,dims_new)
% COP = SPLIT_ROW_BLOCKS(COP,DIMS_NEW) splits the row-blocks of the
% 'tensopmat' object COP into a finer partition of its rows. Operators with
% the same number of rows in different row-blocks, e.g. the coefficients of
% v = [x1;x2] (row-blocks [1;1]) and of M*v (one row-block of 2 rows), can
% then be added or multiplied blockwise, after splitting both to the common
% refinement of their row-blocks.
%
% INPUTS
% - Cop:        'tensopmat' object with p row-blocks;
% - dims_new:   q x 1 array of positive integers, the numbers of rows of
%               the new row-blocks, a refinement of Cop.dims.out: each
%               new row-block lies within one row-block of Cop;
%
% OUTPUTS
% - Cop:        'tensopmat' object with q row-blocks representing the same
%               operator, with Cop.dims.out = dims_new, and each new
%               row-block on the output variables of the row-block it lies
%               in (its row of Cop.depmat.out repeated);
%
% NOTES
% - A 'tensopvar' block of several terms, e.g. of Mv.*Mv + Nv.*Nv, cannot
%   be split.
%

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - split_row_blocks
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
% DJ, 12/06/2026: Initial coding;

% Check the inputs
if ~isa(Cop,'tensopmat')
    error("First argument must be of type 'tensopmat'.")
end
if ~Cop.chkval
    Cop = initialize(Cop);
end
dims_new = dims_new(:);
if ~isnumeric(dims_new) || isempty(dims_new) || any(dims_new<=0) ...
        || any(dims_new~=round(dims_new))
    error("Dimensions of the new row-blocks must be specified as an array of positive integers.")
end
dims_old = Cop.dims.out(:);
nnr_old = cumsum([0;dims_old]);
rends = cumsum(dims_new);
% Each old row-block must end where a new one ends
if rends(end)~=nnr_old(end) || ~all(ismember(nnr_old(2:end),[0;rends]))
    error("The new row-blocks must partition the rows of each row-block of the operator.")
end

% Old row-block containing each new one, the first ending at or after it
[~,blk_old] = max(rends<=nnr_old(2:end)',[],2);
ops_old = Cop.ops;
ops_new = cell(numel(rends),size(ops_old,2));
for i=1:numel(rends)
    k = blk_old(i);
    % A row-block that is not split is kept as it is, without indexing
    if dims_new(i)==dims_old(k)
        ops_new(i,:) = ops_old(k,:);
        continue
    end
    % The rows of the new row-block in the old one, from each nonempty
    % block
    ridcs = (rends(i)-dims_new(i)+1:rends(i)) - nnr_old(k);
    for j=1:size(ops_old,2)
        if ~isempty(ops_old{k,j})
            ops_new{i,j} = ops_old{k,j}(ridcs,1:Cop.dims.in(j));
        end
    end
end
% The new blocks, row-block sizes and output dependence
Cop.ops = ops_new;
Cop.dims.out = dims_new;
Cop.depmat.out = Cop.depmat.out(blk_old,:);
Cop.chkval = true;

end
