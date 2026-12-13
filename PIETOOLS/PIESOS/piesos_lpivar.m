function [prog,Pop,Pmat,Zop] = piesos_lpivar(prog,Z,out,degs,opts)
% [PROG,POP,PMAT,ZOP] = PIESOS_LPIVAR(PROG,Z,OUT,DEGS,OPTS) declares an
% indefinite operator variable, as
%       POP = PMAT*[ZOP{1};...;ZOP{p}]
% where each Zop{i} is a tensor-PI operator, built by `monopmat`, acting
% on the outputs of the rows of the coefficients of Z, a vector of
% distributed polynomials (e.g. a basis of distributed monomials), with the
% factors of its monomials, and mapping to output i of
% the output space OUT.
%
% INPUTS
% - prog:   'struct' specifying a PIESOS program in which to declare the
%           operator variable;
% - Z:      'polyopvar' object, the vector on whose entries Zop{i} acts
%           (block j on the output of row j of Z.C).
%           degs.in, exclude and sep refer to the variables of Z.C, in
%           sorted order;
% - out:    the output space: a 'polyopvar' object, output i being the
%           output of row i of its coefficients (its size and variables,
%           with one copy of each variable), or a struct with fields 'dims'
%           (p x 1 array, the size of each output), 'vars' (1 x M cellstr,
%           the output variables; none if omitted), 'dom' (M x 2 array)
%           and 'depmat' (p x M logical array, on which variables each
%           output depends; all if omitted);
% - degs:   (optional) struct with fields 'in' and 'out', the degrees of
%           the monomials in each of the q blocks of each Zop{i}, for q the
%           number of entries of Z, passed to `monopmat` as DEGS:
%     in:   1 x q cell, element degs.in{i} a di x N cell of the monomial
%           degrees (including 0) in each factor of each input variable
%           of block i, or a di x N array of maximal degrees, for di the
%           number of factors of entry i and N the number of variables of
%           Z;
%    out:   1 x q cell, element degs.out{i} a 1 x M cell of the monomial
%           degrees in each output variable, or a 1 x M array of maximal
%           degrees.
%           If degs is a numeric array or a cell, the same degrees are
%           used for 'in' and 'out'. Defaults to 0;
% - opts:   (optional) struct with fields, passed to `monopmat` as OPTS:
% exclude:  1 x q cell, specifying for each of the operator blocks whether
%           any terms need to be excluded. Element opts.exclude{i} can be a
%           3^N3(i) logical array, where N3(i) is the number of 3-PI
%           variables (appearing both in the input and output) of the
%           operator block i, with element k along direction j set to true
%           to exclude the multiplier term (k=1), lower integral term
%           (k=2), or upper integral term (k=3), along spatial variable j
%           in the list of 3-PI variables (those of Z that are output
%           variables). A single array, or a 3 x 1 array, may also be used
%           for all blocks. By default, no terms are excluded;
%   sep:    1 x q cell, specifying for each of the operator blocks whether
%           to enforce separability along each of the variables. Element
%           opts.sep{i} is a 1 x N3(i) logical array, specifying for each
%           of the 3-PI variables whether the operator is separable along
%           that variable, meaning that the kernel in the upper and lower
%           integrals is the same. A single array may also be used for
%           all blocks. By default, no separability is enforced;
%  otype:   1, 2 or 3, specifying whether to take the pointwise product
%           (1), the proper tensor product (2), or both (3) of the 3-PI
%           operators in constructing the tensor-PI operator basis. If
%           otype==2, block j maps to a copy of an output variable for
%           each factor of entry j depending on it. Defaults to 1;
%
% OUTPUTS
% - prog:   'struct' specifying the same PIESOS program as the input, but
%           with the indefinite operator variable added to the structure;
% - Pop:    'struct' representing the indefinite operator variable, with
%           fields P=Pmat and Z=Zop, so that the operator is Pop.P*Pop.Z;
% - Pmat:   p x r cell, for r the number of block rows of Zop, with
%           Pmat{i,j} an mi x rj 'dpvar' object, constant in the spatial
%           variables, for mi the size of output i and rj the number of
%           rows of block row j of Zop;
% - Zop:    'tensopmat' object [Zop{1};...;Zop{p}] representing the
%           monomial basis operator in terms of which Pop is defined,
%               Pop = Pmat * Zop;
%
% NOTES
% - Unrecognized fields of opts give a warning (PIESOS:unknownOption).
% - A function space of states x_i, each with di copies of the variables
%   on which it depends, is the basis Z with entry i the monomial
%   x_i o ... o x_i of di factors, one per state.
%

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - piesos_lpivar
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
% DJ, 11/28/2026: Initial coding;


% The basis Z, a 'polyopvar' object, and the output space as a basis or a
% struct (fields dims, vars, dom and depmat below); Zop is built on Z
% itself
if nargin<=2
    error("The output space must be specified, as a 'polyopvar' object or a struct.")
end
if nargin<=3
    degs = 0;
end
if nargin<=4
    opts = struct();
end
if ~isa(Z,'polyopvar')
    error("The basis Z must be specified as a 'polyopvar' object.")
end
if ~Z.chkval
    Z = initialize(Z);
end
% Output i of a basis: the size and the variables of the output of row i
% of out.C (one copy of each, see the check below)
if isa(out,'polyopvar')
    if ~out.chkval
        out = initialize(out);
    end
    out = struct('dims',out.C.dims.out(:),'vars',{out.C.vars.out},...
        'dom',out.C.dom.out,'depmat',full(double(out.C.depmat.out)));
elseif ~isstruct(out) || ~isfield(out,'dims')
    error("The output space must be specified as a 'polyopvar' object, or as a struct with field 'dims' (and 'vars', 'dom', 'depmat').")
end
% A struct: without variables, or every output on all variables, unless
% specified
if ~isfield(out,'vars')
    out.vars = cell(1,0);
elseif isa(out.vars,'polynomial')
    out.vars = pvar2varname(out.vars);
end
out.vars = reshape(out.vars,1,[]);
if ~isfield(out,'dom')
    out.dom = zeros(0,2);
end
if ~isfield(out,'depmat')
    out.depmat = true(numel(out.dims),numel(out.vars));
end
% Check the sizes of the domain and of the dependence
if ~isequal(size(out.dom),[numel(out.vars),2]) || ~isequal(size(out.depmat),[numel(out.dims),numel(out.vars)])
    error("The output space must have an M x 2 domain and a p x M dependence, for M variables and p outputs.")
end
out.dims = out.dims(:);

% Check that the output dependence is boolean
if ~islogical(out.depmat)
    if any(any(~ismember(out.depmat,[0;1])))
        error("Distributed monomial degree of the output cannot be set explicitly.")
    end
    out.depmat = logical(out.depmat);
end
check_opts(opts,'piesos_lpivar');

% Declare a basis of operators on this domain, one block row per output:
% the basis Z, every block mapping to the variables of output i, and
% degs.out over the variables of the output space restricted to those of
% output i, per block
if isnumeric(degs) || iscell(degs)
    degs = struct('in',{degs},'out',{degs});
end
% degs.out as a 1 x nZ cell, one element per entry of Z
nZ = size(Z.C.ops,1);
Dout = degs.out;
if ~(iscell(Dout) && numel(Dout)==nZ)
    if ~(iscell(Dout) && isscalar(Dout))
        Dout = {Dout};
    end
    Dout = repmat(Dout,1,nZ);
end
% Block row i: the basis on Z mapping to the variables of output i, with
% degs.out restricted to these variables where given for all of them
Zop = [];
for i=1:size(out.depmat,1)
    is_out = out.depmat(i,:);
    opts_i = opts;
    opts_i.out = struct('vars',{out.vars(is_out)},'dom',out.dom(is_out,:));
    degs_i = degs;
    degs_i.out = Dout;
    for j=1:nZ
        if size(Dout{j},2)==numel(out.vars)
            degs_i.out{j} = Dout{j}(:,is_out);
        end
    end
    Zop = [Zop; monopmat(Z,degs_i,opts_i)];                                 %#ok<AGROW> one per output
end
% Declare an indefinite matrix acting on the operator basis
Z1c = num2cell(ones(1,numel(out.dims)));
Z2c = num2cell(ones(1,numel(Zop.dims.out)));
[prog,Pmat] = sosquadvar(prog,Z1c,Z2c,out.dims,Zop.dims.out);

% Declare the output operator as a struct
Pop = struct();
Pop.P = Pmat;
Pop.Z = Zop;

end