function KCop = int(Cop,vars,dom)
% KCOP = INT(COP,VARS,DOM) returns the integral of the tensor-PI operator
% matrix COP over all its output variables,
%   KCop * x = int_{Omega} (Cop*x)(s) ds,
% where Omega is the output domain of COP, each copy of each output
% variable integrated over its domain.
% KCOP = INT(COP) integrates over the output variables of COP.
%
% INPUTS
% - Cop:    p x d 'tensopmat' object;
% - vars:   (optional) 1 x N 'cellstr', char or 'polynomial' (pvar)
%           array, the variables of integration. Defaults to the output 
%           variables that Cop depends;
% - dom:    (optional) N x 2 'double' array, the interval over which to 
%           integrate with respect to each of the variables;
%
% OUTPUTS
% - KCop:   p x d 'tensopmat' object without output variables, with the
%           input space of Cop;
%
% NOTES
% - Partial integrals are currently not supported: VARS must include each
%   output variable that Cop depends on, integrated over its full domain. A
%   variable of Cop.vars.out that no row depends on (e.g. s2 in v(1) =
%   x1(s1), for v = [x1(s1); x2(s1,s2)]) is not required, and gives a
%   factor b-a if included (see below).
% - Every copy of a variable is integrated over, so that for a row-block
%   with d copies of s in [a,b] is integrated over [a,b]^d.
% - A row-block that does not depend on a variable in VARS is constant in
%   it, and is multiplied by the length b-a of its interval.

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

if ~Cop.chkval
    Cop = initialize(Cop);
end

% Variables of integration, as a 1 x N cellstr. Cop.vars.out may list
% variables no row depends on, e.g. after indexing a row of a vector
vars_dep = Cop.vars.out(any(Cop.depmat.out>0,1));
if nargin<2
    vars = vars_dep;
end
% Names from pvars, a char or a cellstr
if isa(vars,'polynomial')
    if ~ispvar(vars)
        error("Variables of integration must be specified as 'cellstr' or array of 'pvar' objects.")
    end
    vars = pvar2varname(vars);
elseif ischar(vars)
    vars = {vars};
elseif ~iscellstr(vars)
    error("Variables of integration must be specified as 'cellstr' or array of 'pvar' objects.")
end
vars = reshape(vars,1,[]);
N = numel(vars);
[is_out,idcs_out] = ismember(vars,Cop.vars.out);
% Intervals: by default the domains of the output variables
if nargin<3
    if ~all(is_out)
        error("Intervals of integration must be specified for variables that are not output variables of the operator.")
    end
    dom = Cop.dom.out(idcs_out,:);
elseif ~isnumeric(dom) || ~isequal(size(dom),[N,2])
    error("Intervals of integration must be specified as an N x 2 array, a row [a,b] for each of the N variables.")
end
% Only over the full output domain, so that every copy of a variable is
% integrated over its whole interval (no region of the copies to build)
if numel(unique(vars))<N
    error("Each variable may be integrated over only once.")
elseif ~all(ismember(vars_dep,vars))
    error("Partial integrals are not supported: the variables of integration must include all output variables of the operator.")
elseif ~isequal(dom(is_out,:),Cop.dom.out(idcs_out(is_out),:))
    error("Each output variable must be integrated over its full domain.")
end
L_arr = reshape(dom(:,2)-dom(:,1),1,[]);    % size of intervals

% Integrate each block over the output space of its row, with ncps(l)
% copies of vars{l} (one for a variable the row does not depend on).
% deps_blk(l) gives the copies of vars{l} the block integrates over itself. 
% The block is constant in the other variables, so that integration
% results in scaling by L_arr(s).
p = size(Cop.ops,1);
Kops = Cop.ops;
for k=find(~cellfun('isempty',Cop.ops(:)))'
    op = Cop.ops{k};
    i = mod(k-1,p)+1;
    ncps = ones(1,N);
    ncps(is_out) = max(Cop.depmat.out(i,idcs_out(is_out)),1);
    deps_blk = zeros(1,N);
    if isa(op,'tensopvar')
        % Functional over all copies of the output variables of the block.
        % A block to R (e.g. the constant of u'*u-1) is kept as it is,
        % not converted to 'intop'
        [is_blk,idcs_blk] = ismember(vars,op.vars.out);
        deps_blk(is_blk) = op.deps.out(idcs_blk(is_blk));
        if any(op.deps.out)
            Kop = int(op);
        else
            Kop = op;
        end
    elseif isa(op,'intop')
        % A functional maps to R --> constant in all variables. Its 'int'
        % gives the factor of one copy of each
        deps_blk = ones(1,N);
        Kop = int(op,vars,dom);
    else
        % Matrix acting on R, a function of the variables in it. Integrate
        % it as a polynomial. With several copies of such a variable in
        % the row (e.g. s_1, s_2), the matrix has no copy to depend on
        deps_blk = double(ismember(vars,native_vars(op)));
        Kop = op;
        for l=find(deps_blk)
            if ncps(l)>1
                error("Blocks of type 'double', 'polynomial' or 'dpvar' depending on '%s' are not supported in a row-block with several copies of '%s'.",vars{l},vars{l})
            end
            Kop = int(Kop,polynomial(vars(l)),dom(l,1),dom(l,2));
        end
    end
    % Scale by the interval length of each copy not integrated over above
    fac = prod(L_arr.^(ncps-deps_blk));
    if fac~=1
        Kop = fac*Kop;
    end
    Kops{k} = Kop;
end
% The input space is that of Cop, but the output has no variables. Declare
% KCop manually, as constructor cannot infer dimensions of empty blocks.
KCop = Cop;
KCop.ops = Kops;
KCop.vars.out = cell(1,0);
KCop.dom.out = zeros(0,2);
KCop.depmat.out = zeros(p,0);

end
