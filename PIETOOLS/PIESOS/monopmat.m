function Zop = monopmat(Z,degs,opts)
% ZOP = MONOPMAT(Z,DEGS,OPTS) constructs a basis of tensor-PI operators
% acting on the entries of a vector Z of distributed polynomials,
%       ZOP = blkdiag(Zop{1},...,Zop{q})
% where Zop{i} acts on the output of row i of the coefficients Z.C (entry i
% of Z, for a basis of monomials). If the monomials in row i are tensor
% products of di factors, Zop{i} is a tensor product of di PI operators,
%   Zop{i} = Zop{i,1} o ... o Zop{i,di},
%   Zop{i,k}: L2^{nik}[Omega_in{i,k}] --> L2^{mik}[Omega_out{i,k}],
% factor k acting on the output of factor k of these monomials: nik is its
% size, and Omega_in{i,k} the domain of the variables it depends on.
%
% INPUTS
% - Z:      q x 1 'polyopvar' object, a vector of distributed polynomials,
%           e.g. a basis of distributed monomials. The
%           coefficients in Z.C must be tensor-PI operators with a
%           Kronecker product of the outputs of their factors
%           (otype(1)=2, or a single factor), without nested factors, and
%           the monomials in a row of Z.C must have the same factors:
%           number, sizes and variables. The N variables of Z are those of
%           Z.C.vars.out (sorted), to which degs.in, exclude and sep refer;
% - degs:   (optional) struct with fields
%       'in':   1 x q cell, specifying the degrees of the input variables
%               in each operator block. Element degs.in{i} can be a
%               di x N cell, specifying the monomial degrees (including 0)
%               in each factor of each of the N variables of Z, a single
%               row being used for all factors. It can also be a di x N
%               array of maximal monomial degrees, where a single row (or a
%               scalar, for all variables) gives the maximal degree of each
%               variable summed over the factors that depend on it, split
%               over these (e.g. 3 over 2 factors as [2;1]). Entries for a
%               variable on which a factor does not depend are ignored;
%       'out':  1 x q cell, specifying the degrees of the output variables
%               in each operator block. Each element degs.out{i} can be a
%               1 x M cell, specifying the degrees of the monomial basis
%               in each of the M output variables, or a 1 x M array (or a
%               scalar) specifying the maximal degree in each. They are
%               used in the first factor mapping to each variable.
%       A numeric array or 1 x 1 cell is used for all blocks, and the N
%       (M) columns may be restricted to the variables on which the block
%       depends (all M, for the output). If DEGS is not a struct, but a
%       numeric array or a cell, the same DEGS is used for 'in' and 'out'.
%       Defaults to 0;
% - opts:   (optional) struct with fields
%       'exclude':  1 x q cell, specifying for each of the operator blocks
%               whether any terms need to be excluded. Element
%               opts.exclude{i} can be a 3^N3(i) logical array, for N3(i)
%               the number of 3-PI variables of block i (the variables of
%               Z on which it depends that are output variables), with
%               element k along direction j set to true to exclude the
%               multiplier term (k=1), lower integral term (k=2), or upper
%               integral term (k=3), along 3-PI variable j of the block. A
%               single 3^N3 logical array, for all N3 3-PI variables, may
%               also be specified, to be used for all blocks. A 3 x 1
%               array e may be specified instead of the full array, to
%               exclude every term of which the type is excluded along
%               any of the 3-PI variables of the block. By default, no
%               terms are excluded;
%       'sep':  1 x q cell, specifying for each of the operator blocks
%               whether to enforce separability along each of its 3-PI
%               variables (1 x N3(i) logical array), meaning that the
%               kernel in the upper and lower integrals is the same. A
%               single 1 x N3 logical array (or scalar) may also be
%               specified, to be used for all blocks. By default, no
%               separability is enforced;
%       'otype':  q x 1 array specifying for each block the type of
%               product of the PI operators of its factors: 1 for the
%               pointwise product, 2 for the proper tensor product, or 3
%               for both, splitting the block into a block row of type 1
%               followed by one of type 2, acting on the same entry. A
%               scalar otype is used for all blocks. Defaults to 1. A
%               1 x 2 array [otype,2], or a q x 2 array, also specifies
%               the product along the input, which must be 2;
%       'out':  struct with fields 'vars' (1 x M cellstr or 'polynomial')
%               and 'dom' (M x 2 array), the output variables of Zop and
%               their domains. Each block maps to functions of all of them:
%               variables of Z not listed are integrated out, and listed
%               variables on which a block does not depend are output-only
%               variables of the block (its output is constant in them,
%               but for the monomials of degs.out). Defaults to the
%               variables of Z on which some entry depends;
%
% OUTPUTS
% - Zop:    'tensopmat' object representing a basis of operators of
%           specified degrees on the outputs of the rows of Z.C. Block
%           column i acts on the output of row i, in block row i, or, if
%           blocks are split (otype 3), in the one or two block rows of
%           block i, in the order of the blocks. A pointwise block row has
%           one row for each distinct product of rows of the factors,
%           scaled by the square root of the number of orders it stands
%           for (see NOTES);
%
% NOTES
% - Factor k of a block depends on the variables of factor k of the
%   monomials, and maps to these (the 3-PI variables of the factor) and to
%   the output-only variables of the block. With otype 2, the output has a
%   copy of a variable for each factor mapping to it, numbered over the
%   factors in order: for x1(s1) o x2(s1,s2), the copies
%   s1_1, s1_2 and s2_1. The output-only variables are mapped to by each
%   factor that has variables (by the first factor if none has any).
% - A factor without variables (e.g. an ODE state) gives a factor without
%   variables in the block: the identity on R^nik.
% - The types of output coincide if no variable is shared by two factors:
%   otype 3 then gives a single block row of otype 1.
% - For factors of the same state, with the same coefficient factor in Z.C, 
%   variables and separability, pointwise products of the same rows in 
%   different orders are identical, and only one order is retained.
% - Option 'exclude' of a block, for a factor that does not depend on some
%   3-PI variables of the block: a term of the factor is kept if the block
%   keeps it for some type along these variables. Integral terms along a
%   variable on which the factor does not depend would only multiply its
%   multiplier term by polynomials in that variable.
% - A function space of states x_i, each with di copies of the variables
%   on which it depends, is the basis Z with entry i the monomial
%   x_i o ... o x_i of di factors (row [i,...,i] of Z.Z), one per state.
% - Unrecognized fields of opts give a warning (PIESOS:unknownOption).

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - monopmat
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


%% Process the inputs
if nargin<=1
    degs = 0;
end
if nargin<=2
    opts = struct();
end
if ~isa(Z,'polyopvar')
    error("The basis must be specified as a 'polyopvar' object.")
end
if ~Z.chkval
    Z = initialize(Z);
end
% Block i acts on the output of row i of Z.C: the factors of that output,
% the variables on which each depends and its size
C = Z.C;
q = size(C.ops,1);
vars_in = reshape(C.vars.out,1,[]);
dom_in = C.dom.out;
N = numel(vars_in);
[fdep_in,fdims] = basis_factors(C,vars_in);
% Variables on which each block depends
is_dep_in = false(q,N);
for j=1:q
    is_dep_in(j,:) = any(fdep_in{j},1);
end

if isnumeric(degs) || isa(degs,'cell')
    % Assume the same maximal degree is used for input and output
    degs = struct('in',{degs},'out',{degs});
elseif ~isa(degs,'struct') || ~isfield(degs,'in') || ~isfield(degs,'out')
    error("Options 'degs' must be specified as a struct with fields 'in' and 'out'.")
end
check_opts(opts,'monopmat',struct('exclude',[],'sep',[],'otype',[], ...
    'out',struct('vars',[],'dom',[])));

% The output variables: all variables of Z used, unless specified
if isfield(opts,'out')
    if ~isstruct(opts.out) || ~isfield(opts.out,'vars') || ~isfield(opts.out,'dom')
        error("Option 'out' must be a struct with fields 'vars' and 'dom'.")
    end
    % Distinct variable names (cellstr or 'polynomial'), an interval each
    vars_out = opts.out.vars;       dom_out = opts.out.dom;
    if isa(vars_out,'polynomial')
        vars_out = pvar2varname(vars_out);
    elseif ~iscellstr(vars_out)
        error("Output variable names should be specified as 1 x M cellstr array.")
    end
    vars_out = reshape(vars_out,1,[]);
    if numel(unique(vars_out))~=numel(vars_out)
        error("Variable names should be distinct.")
    elseif ~isequal(size(dom_out),[numel(vars_out),2])
        error("Number of intervals should match number of variables.")
    end
else
    % The variables of Z on which some block depends
    is_used = any(is_dep_in,1);
    vars_out = vars_in(is_used);    dom_out = dom_in(is_used,:);
end
M = numel(vars_out);
% Keep track of how many variables map from input to output
[vars_shared,N3_idcs_in,N3_idcs_out] = intersect(vars_in,vars_out,'stable');
N3 = numel(vars_shared);
if any(any(dom_in(N3_idcs_in,:)~=dom_out(N3_idcs_out,:)))
    error("Output variables that are variables of Z must have the same domain.")
end
% Each block maps to all output variables: its 3-PI variables are those of
% its input that are output variables
is_dep3 = is_dep_in(:,N3_idcs_in);
N3_arr = sum(is_dep3,2);



%% Process the options, per block
% Terms to exclude: per block a 3^Ni logical array over its Ni 3-PI
% variables, from a 3 x 1 array (a term excluded if its type is excluded
% along any of them), a 3^N3 array over all 3-PI variables (sliced to those
% of the block), or a 1 x q cell of either, one per block
if isfield(opts,'exclude')
    excl = opts.exclude;
else
    excl = false(3,1);
end
% Check the format: a 1 x q cell, or a 3 x 1 or 3^N3 logical array
is_cell = iscell(excl);
if N3>0
    if is_cell && numel(excl)~=q
        error("Option 'exclude' should be specified as a 1 x q cell for q coupled states.")
    elseif ~is_cell && ~(islogical(excl) || (isnumeric(excl) && all(ismember(excl(:),[0;1]))))
        error("Option 'exclude' must be specified as cell or logical array.")
    elseif ~is_cell && numel(excl)~=3 && numel(excl)~=3^N3
        error("Option 'exclude' must be specified as 3^N = 3 x ... x 3 logical array for N spatial variables.")
    end
end
% The 3^Ni array of excluded terms of each block
exclude_cell = cell(1,q);
for j=1:q
    Ni = N3_arr(j);
    if is_cell && N3>0
        e = excl{j};
        if ~islogical(e) || (numel(e)~=3 && numel(e)~=3^Ni)
            error("Each element of the option 'exclude' must be specified as a 3 x 1 or 3 x ... x 3 logical array, corresponding to the spatial dimensionality of the state.")
        end
    elseif ~is_cell && N3>0 && numel(excl)~=3
        % The array over all 3-PI variables, at the multiplier term along
        % those on which the block does not depend
        idcs = repmat({1:3},1,N3);
        idcs(~is_dep3(j,:)) = {1};
        e = reshape(excl,[3*ones(1,N3),1]);
        e = e(idcs{:});
    else
        e = excl;
    end
    if Ni==0
        % The only term is the multiplier: excluded if an array for all
        % blocks excludes the multiplier, never by a cell
        exclude_cell{j} = ~is_cell && N3>0 && logical(e(1));
    elseif numel(e)==3
        % Excluded if its type is excluded along any 3-PI variable
        E = logical(e(:));
        for i=2:Ni
            E = E | reshape(logical(e),[ones(1,i-1),3,1]);
        end
        exclude_cell{j} = reshape(E,[3*ones(1,Ni),1,1]);
    else
        exclude_cell{j} = reshape(logical(e),[3*ones(1,Ni),1,1]);
    end
end

% Extract separability options
if ~isfield(opts,'sep')
    % Default to no separability
    is_sep = false(1,N3);
else
    is_sep = opts.sep;
    if isnumeric(is_sep)
        is_sep = logical(is_sep);
    end
end
if islogical(is_sep)
    % Separability is the same for all state vectors
    if isscalar(is_sep)
        is_sep = repmat(is_sep,1,N3);
    elseif numel(is_sep)~=N3
        error("Option 'sep' must be specified as a 1 x N logical array, for N spatial variables.")
    end
    is_sep = reshape(is_sep,1,N3);
    sep_cell = cell(1,q);
    for j=1:q
        sep_cell{j} = is_sep(is_dep3(j,:));
    end
elseif isa(is_sep,'cell')
    % A different separability option is specified for each state
    if numel(is_sep)~=q
        error("Option 'sep' must be specified as 1 x q cell for q coupled states.")
    end
    sep_cell = is_sep;
    for j=1:q
        if ~islogical(sep_cell{j}) || numel(sep_cell{j})~=N3_arr(j)
            error("Each field of option 'sep' must be specified as a 1 x Ni logical array, for Ni the spatial dimensionality of the state.")
        end
    end
end
% Update the exclude array to account for separability
for j=1:q
    exclude_arr = exclude_cell{j};
    indcs_full = [repmat({1:3},1,N3_arr(j)),{1}];
    for i=find(sep_cell{j})
        % If upper integral is excluded, lower integral must be too
        indcs_tmp2 = indcs_full;    indcs_tmp2{i} = 2;
        indcs_tmp3 = indcs_full;    indcs_tmp3{i} = 3;
        exclude_arr(indcs_tmp2{:}) = exclude_arr(indcs_tmp2{:}) | exclude_arr(indcs_tmp3{:});
        % Exclude upper integral if we enforce separability
        exclude_arr(indcs_tmp3{:}) = true;
    end
    exclude_cell{j} = exclude_arr;
end

% Check that the type of product is appropriate
if ~isfield(opts,'otype')
    % By default, use pointwise product
    otype = [1,2];
else
    otype = opts.otype;
end
% The type of product of each block, as q x 2 array: along the
% output (1, 2, or 3 for both) and the input (2)
if isscalar(otype)
    otype = [otype,2];
end
if isequal(size(otype),[1,2])
    % The same type for all blocks
    otype = repmat(otype,q,1);
elseif isequal(size(otype),[q,1])
    % The type along the output of each block
    otype = [otype,2*ones(q,1)];
elseif ~isequal(size(otype),[q,2])
    error("Type of product must be specified as a scalar or 1 x 2 array, or as a q x 1 or q x 2 array for q blocks.")
end
if any(~ismember(otype(:,1),[1;2;3])) || any(~ismember(otype(:,2),[1;2]))
    error("Type of product used in declaring the operator must be specified as either 1 or 2, or 3 for both along the output.")
end
if any(otype(:,2)==1)
    error("Pointwise product of the inputs is not supported.")
end
% Both types of product (otype 3): a block row of type 1 and one of type 2,
% acting on the same block. If no variable is shared by two factors, the
% two types coincide (as for a single factor): a block row of type 1 only
is_shared = cellfun(@(D) any(sum(D,1)>1),fdep_in);
otype(otype(:,1)==3 & ~is_shared,1) = 1;

% Extract the full list of monomials to use in defining the operator: per
% factor of each block for the input, a single row for the output
degs_in = process_degs(degs.in,fdep_in);
degs_out = process_degs(degs.out,repmat({true(1,M)},q,1));



%% Declare the actual operator
ops = cell(0,q);
for j=1:q
    dj = size(fdep_in{j},1);
    % Output-only variables of the block, mapped to by each factor with
    % variables, or by the first factor if none has any
    is_out_only = true(1,M);
    is_out_only(N3_idcs_out(is_dep3(j,:))) = false;
    has_vars = any(fdep_in{j},2);
    if ~any(has_vars)
        has_vars(1) = true;
    end
    % 3-PI variables of each factor, among those of the block: the
    % dimensions of exclude_cell{j}, in the order of the 3-PI variables
    fdep3 = fdep_in{j}(:,N3_idcs_in(is_dep3(j,:)));

    % Each factor: its function space, monomials and terms, and its
    % parameters for a tensor-product output (rows of its own); those of a
    % pointwise output are taken from these below. Also its separability,
    % and a label of each of its rows, to find equal rows of factors
    fctrs = struct('vars',cell(dj,1),'dom',[],'ZL',[],'ZR',[],'nZL',[],'params',[],'sep',[],'lab',[]);
    nr_op_list = zeros(dj,1);           % number of rows in each operator
    is_mapped = false(1,M);             % output variables of earlier factors
    for k=1:dj
        nj = fdims{j}(k);
        % Input: the variables of factor k; output: those that are output
        % variables (3-PI), and the output-only variables of the block
        is_in_k = fdep_in{j}(k,:);
        is_out_k = false(1,M);
        is_out_k(N3_idcs_out(is_in_k(N3_idcs_in))) = true;
        is_out_k = is_out_k | (is_out_only & has_vars(k));
        vars_k = struct('in',{vars_in(is_in_k)},'out',{vars_out(is_out_k)});
        dom_k = struct('in',dom_in(is_in_k,:),'out',dom_out(is_out_k,:));
        Nk = numel(vars_k.in);
        % Positions, in the input and output variables of this factor, of
        % the 3-PI variables (in input order), of the output-only and of
        % the input-only variables
        [~,N3_idcs_k_in,N3_idcs_k_out] = intersect(vars_k.in,vars_k.out,'stable');
        N1_idcs_k = setdiff(1:numel(vars_k.out),N3_idcs_k_out);
        N2_idcs_k = setdiff(1:Nk,N3_idcs_k_in);
        N3_k = numel(N3_idcs_k_in);

        % Monomials in terms of which the operator is defined; the output
        % monomials of a variable only in the first factor mapping to it
        ZR_k = degs_in{j}(k,is_in_k(is_dep_in(j,:)));
        ZL_k = degs_out{j}(1,is_out_k);     % 1 x 0 (not 0 x 0) if none
        ZL_k(is_mapped(is_out_k)) = {0};
        is_mapped = is_mapped | is_out_k;
        for v=1:numel(ZR_k)
            if ~ismember(0,ZR_k{v})
                error("Monomial basis in independent variables must include constant monomial.")
            end
            % Make sure constant monomial is in first index
            ZR_k{v} = sort(ZR_k{v});
        end
        nZL_arr = cellfun(@numel,ZL_k);         nZL_k = prod(nZL_arr);
        nZR_arr = cellfun(@numel,ZR_k);         nZR_k = prod(nZR_arr);

        % Terms of the factor: those kept in the block for some type along
        % the 3-PI variables of the block on which it does not depend
        include_k = ~exclude_cell{j};
        for d=find(~fdep3(k,:))
            include_k = any(include_k,d);
        end
        include_k = reshape(include_k,[3*ones(1,N3_k),1,1]);
        is_sep_k = sep_cell{j}(fdep3(k,:));

        % Keep track of which parameters are multipliers, and which
        % parameters are equal due to separability
        nparams = 3^N3_k;
        is_mult_params = false(nparams,N3_k);
        rtn2full_idcs = reshape(1:nparams,[3*ones(1,N3_k),1,1]);
        for i=1:N3_k
            if is_sep_k(i)
                % Set parameter of upper integral equal to that of lower
                % integral
                idx_old = [repmat({1:3},1,N3_k),{1}];
                idx_old{i} = 3;
                idx_new = [repmat({1:3},1,N3_k),{1}];
                idx_new{i} = 2;
                rtn2full_idcs(idx_old{:}) = rtn2full_idcs(idx_new{:});
            end
            % Indicate which parameters are multiplier along variable i
            mult_idcs = (1:3^(i-1))' + (0:3^(N3_k-i)-1)*3^i;
            is_mult_params(mult_idcs,i) = true;
        end
        is_mult_params = is_mult_params(include_k(:),:);

        % Number of rows in each term (distinct integral), excluding right-
        % monomials in multiplier directions, and in the operator. Indexed
        % as (1,idcs): the empty column idcs of a factor without variables
        % would otherwise give a 0 x 0 product, and no term
        nr_term = prod(nZL_arr(1,N1_idcs_k),2)*prod(nZL_arr(1,N3_idcs_k_out).*(nZR_arr(1,N3_idcs_k_in).^(1-is_mult_params)),2)*prod(nZR_arr(1,N2_idcs_k),2);
        nr_op_list(k) = nj*sum(nr_term);

        % Set indices for all right-monomials
        if any(nZR_arr)
            zr_idcs_full = permute(reshape(1:nZR_k,[nZR_arr(end:-1:1),1]),[Nk:-1:1,Nk+1]);
            rtn_idcs_ZR = [cellfun(@(a)1:a,num2cell(nZR_arr),'UniformOutput',false),{1}];
        else
            zr_idcs_full = 1;
            rtn_idcs_ZR = {1,1};
        end
        % Declare all the parameters to include, term ll in the rows after
        % those of the terms before it
        params = cell([3*ones(1,N3_k),1]);
        params_rtn = params(include_k);     % excluded parameters will be set to 0
        r_strt = 0;
        % Linear index of each term kept, and labels of its rows (below)
        term_idcs = find(include_k);
        labs = cell(numel(params_rtn),1);
        for ll=1:numel(params_rtn)
            % Set row and column indices to include all monomials that
            % appear in the parameters, accounting for exclusion of
            % right-monomials in multiplier terms
            mult_mask = false(1,Nk);
            mult_mask(N3_idcs_k_in(is_mult_params(ll,:))) = true;
            rtn_idcs_ZR_ll = rtn_idcs_ZR;
            rtn_idcs_ZR_ll([mult_mask,false]) = {1};     % Keep only first monomial
            zr_idcs_ll = zr_idcs_full(rtn_idcs_ZR_ll{:});
            % Label of each row of this term, in the order of the rows set
            % below: [left monomial, term, component, exponents of the
            % right monomial].
            exps_zr = zeros(numel(zr_idcs_ll),Nk);
            if Nk>0
                zr_subs = cell(1,Nk);
                [zr_subs{Nk:-1:1}] = ind2sub([nZR_arr(end:-1:1),1],zr_idcs_ll(:));
                for v=1:Nk
                    exps_zr(:,v) = ZR_k{v}(zr_subs{v});
                end
            end
            [idcs_zr,idcs_zl,idcs_comp] = ndgrid(1:numel(zr_idcs_ll),1:nZL_k,1:nj);
            labs{ll} = [idcs_zl(:),repmat(term_idcs(ll),numel(idcs_zr),1),idcs_comp(:),exps_zr(idcs_zr(:),:)];
            % Set row and column indices of sparse matrix C, defining a
            % vector of monomials as
            %   Zfull = kron(eye(nZ),ZL)' * C * ZR
            c_idcs_ll = repmat(zr_idcs_ll(:),nZL_k,1);
            r_idcs_ll = (0:numel(c_idcs_ll)-1)'*nZL_k + repelem((1:nZL_k)',numel(zr_idcs_ll),1);
            % Account for number of state variables
            %   kron(n,Zfull) = kron(eye(n*nZ),ZL)' * C * kron(eye(n),ZR)
            c_idcs = repmat(c_idcs_ll,nj,1) + repelem((0:nj-1)'*nZR_k,numel(c_idcs_ll),1);
            r_idcs = repmat(r_idcs_ll,nj,1) + repelem((0:nj-1)'*nr_term(ll)*nZL_k,numel(r_idcs_ll),1);
            params_rtn{ll} = sparse(r_strt+r_idcs,c_idcs,1,nr_op_list(k)*nZL_k,nj*nZR_k);
            r_strt = r_strt + r_idcs(end);
        end
        params(include_k) = params_rtn;
        params(:) = params(rtn2full_idcs);      % account for separability

        fctrs(k) = struct('vars',vars_k,'dom',dom_k,'ZL',{ZL_k},'ZR',{ZR_k}, ...
            'nZL',nZL_k,'params',{params},'sep',is_sep_k,'lab',vertcat(labs{:}));
    end

    % A block row for each type of product (two for otype 3)
    if otype(j,1)==3
        otypes_j = [1,2;2,2];
    else
        otypes_j = otype(j,:);
    end
    % Rows of the pointwise product to keep. For factors of the same state
    % and coefficient factor (a group), products of the same rows in
    % another order are the same function. A row's function is fixed by the
    % multiset of labels (without left monomial) per group and the left
    % monomial of each factor, as the left monomial of each output variable
    % is in one factor only. Keep the first row of each, with weight
    % sqrt(number of rows it stands for). 
    keep_idcs = (1:prod(nr_op_list))';
    is_reduced = false;
    if dj>1 && any(otypes_j(:,1)==1) && all(nr_op_list>0)
        grp = 1:dj;                     % first factor of the group of each
        cols_j = find(~cellfun(@isempty,C.ops(j,:)));
        for k=2:dj
            for k0=find(grp(1:k-1)==1:k-1)
                is_same = isequal({fctrs(k).vars,fctrs(k).sep},{fctrs(k0).vars,fctrs(k0).sep});
                for col=cols_j
                    blk = C.ops{j,col};
                    is_same = is_same && nnz(Z.Z(col,:))==dj && Z.Z(col,k)==Z.Z(col,k0) ...
                        && isequal(blk.ops(:,k),blk.ops(:,k0));
                end
                if is_same
                    grp(k) = k0;
                    break
                end
            end
        end
        if any(grp~=1:dj)
            % Row of each factor in each row of the product (last factor
            % fastest), replaced by the sorted ids of the labels per group,
            % and the left monomial of each factor
            rsubs = cell(1,dj);
            [rsubs{dj:-1:1}] = ind2sub([nr_op_list(end:-1:1).',1],keep_idcs);
            key = [rsubs{:}];
            zl_key = zeros(size(key));
            for k=1:dj
                zl_key(:,k) = fctrs(k).lab(key(:,k),1);
            end
            for g=unique(grp(grp~=1:dj))
                ks_g = find(grp==g);
                lab_g = vertcat(fctrs(ks_g).lab);
                [~,~,lab_ids] = unique(lab_g(:,2:end),'rows');
                offsets = cumsum([0,nr_op_list(ks_g(1:end-1)).']);
                key(:,ks_g) = sort(lab_ids(key(:,ks_g)+offsets),2);
            end
            % First row of each distinct function (keep_idcs), and the kept
            % row that represents each row (rep_idcs)
            [~,keep_idcs,rep_idcs] = unique([zl_key,key],'rows','stable');
            wgts = sqrt(accumarray(rep_idcs,1));
            is_reduced = numel(keep_idcs)<numel(rep_idcs);
        end
    end
    for t=1:size(otypes_j,1)
        for k=1:dj
            F = fctrs(k);
            params = F.params;
            nr = nr_op_list(k);
            if otypes_j(t,1)==1 && dj>1
                % Pointwise product: row (r_prev,r_k,r_post) of the product
                % is row r_k of factor k, with the same left monomial: the
                % rows of its parameters, repeated over the rows of the
                % preceding and following factors (selected as columns of
                % the transpose, sparse arrays being stored by column), for
                % the rows kept. Their weights go in the first factor only
                rmap = repmat(reshape(1:nr*F.nZL,F.nZL,1,nr),[1,prod(nr_op_list(k+1:end)),1,prod(nr_op_list(1:k-1))]);
                rmap = reshape(rmap,F.nZL,[]);
                rmap = rmap(:,keep_idcs);
                for ii=find(~cellfun(@isempty,params(:)))'
                    Pt = params{ii}.';
                    params{ii} = Pt(:,rmap(:)).';
                    if k==1 && is_reduced
                        % nZL parameter rows per row
                        params{ii} = kron(wgts,ones(F.nZL,1)).*params{ii};
                    end
                end
                nr = numel(keep_idcs);
            end
            % Declare the operator in factor k
            Zop_k = sopvar(params,F.vars,F.ZL,F.ZR,F.dom,[nr,fdims{j}(k)]);

            % Take tensor product of the operators of the factors
            if k==1
                % Cell route, so that the variables are stored sorted
                Zop_j = tensopvar({Zop_k});
                Zop_j.otype = otypes_j(t,:);
            else
                Zop_j = otimes(Zop_j,Zop_k,otypes_j(t,:));
            end
        end
        % A block row acting on block j
        ops(end+1,:) = cell(1,q);                                           %#ok<AGROW> at most 2q rows
        ops{end,j} = Zop_j;
    end
end
Zop = tensopmat(ops);

end
% % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % %



%% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %%
function [fdep,fdims] = basis_factors(C,vars)
% [FDEP,FDIMS] = BASIS_FACTORS(C,VARS) returns the factors of the output of
% each row of the coefficients C of a vector of distributed polynomials, on
% which the blocks of the basis operator act: the variables on which each
% factor depends, and its size.
%
% INPUTS
% - C:      q x nZ 'tensopmat', the coefficients Z.C;
% - vars:   1 x N cellstr, the output variables of C, C.vars.out;
%
% OUTPUTS
% - fdep:   q x 1 cell; fdep{i} is a di x N logical array, row k the
%           variables on which factor k of the output of row i depends;
% - fdims:  q x 1 cell; fdims{i} is a di x 1 array, the size of each
%           factor of the output of row i;

q = size(C.ops,1);
fdep = cell(q,1);       fdims = cell(q,1);
for i=1:q
    cols = find(~cellfun(@isempty,C.ops(i,:)));
    if isempty(cols)
        error("Row %d of Z.C is zero: the entries of Z must be nonzero.",i)
    end
    for j=cols
        % Each nonzero block: a 'tensopvar' of unnested factors, combined
        % by a tensor product
        blk = C.ops{i,j};
        if ~isa(blk,'tensopvar')
            error("The coefficients of Z must be tensor-PI operators (row %d, column %d is not).",i,j)
        elseif any(cellfun(@(f) isa(f,'tensopvar'),blk.ops(:)))
            error("Coefficients of Z with nested factors, e.g. a pointwise product of states in a tensor product, are not supported (row %d, column %d).",i,j)
        elseif blk.otype(1)==1 && size(blk.ops,2)>1
            error("The monomials of Z must be tensor products of the variables, as in dmonomials, not elementwise products (row %d, column %d).",i,j)
        end
        % Columns of depmat.out follow blk.vars.out
        [~,loc] = ismember(blk.vars.out,vars);
        dep_ij = false(size(blk.ops,2),numel(vars));
        dep_ij(:,loc) = logical(blk.depmat.out);
        if j==cols(1)
            fdep{i} = dep_ij;       fdims{i} = blk.dims(:,1);
        elseif ~isequal(dep_ij,fdep{i}) || ~isequal(blk.dims(:,1),fdims{i})
            % One block acts on all monomials of the row, factor by factor
            error("The monomials in row %d of Z.C must have the same factors (number, sizes and variables), e.g. not both x1 o x2 and x2 o x1.",i)
        end
    end
end

end
% % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % %



%% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %%
function degs = process_degs(degs,fdep)
% DEGS = PROCESS_DEGS(DEGS,FDEP) checks the monomial degrees DEGS of
% MONOPMAT, and expands them to the full list of monomial degrees in each
% factor and each variable of each block.
%
% INPUTS
% - degs:   numeric array, or 1 x q (or scalar) cell, of monomial degrees,
%           as degs.in or degs.out of MONOPMAT;
% - fdep:   q x 1 cell; fdep{j} is a dj x N logical array, the variables on
%           which each of the dj factors of block j depends;
%
% OUTPUTS
% - degs:   1 x q cell; degs{j} is a dj x Nj cell of vectors of monomial
%           degrees in each factor and each of the Nj variables of block j
%           (0 for a variable on which the factor does not depend);

q = numel(fdep);
% Largest number of factors of a block, over the blocks
nfctrs_max = max([0;cellfun(@(D) size(D,1),fdep(:))]);

% If degrees are specified for only one state, repeat for all states
if isnumeric(degs)
    % The same maximal monomial degree is used for all states
    degs = repmat({degs},1,q);
elseif isa(degs,'cell') && isscalar(degs)
    % The same full monomial list is used for all states
    degs = repmat(degs,1,q);
elseif ~isa(degs,'cell') || numel(degs)~=q
    error("Degrees must be specified as integer array or 1 x q cell for q inputs.")
end

% Check the monomial degrees for each of the states
for j=1:q
    degval = degs{j};
    N = size(fdep{j},2);
    is_dep = any(fdep{j},1);
    fdep_j = fdep{j}(:,is_dep);         % factors x variables of the block
    [nfctrs,Nj] = size(fdep_j);
    if Nj==0
        degs{j} = cell(nfctrs,0);
        continue
    end
    if isnumeric(degval)
        % The maximal monomial degrees are specified
        if isscalar(degval)
            % Same cumulative degree for each of the variables
            degval = degval*ones(1,Nj);
        elseif size(degval,2)==N
            % Retain only cumulative degree for relevant variables
            degval = degval(:,is_dep);
        elseif size(degval,2)~=Nj
            error("Column dimension of maximal degree array must match total number of spatial variables.")
        end
        % Make sure monomial degrees are specified for each factor
        if size(degval,1)==1
            % Split the degree of each variable over the factors that
            % depend on it, the larger parts first
            deg_max = degval;
            degval = zeros(nfctrs,Nj);
            for v=1:Nj
                fidcs = find(fdep_j(:,v));
                for t=1:numel(fidcs)
                    degval(fidcs(t),v) = ceil(deg_max(v)/(numel(fidcs)-(t-1)));
                    deg_max(v) = deg_max(v) - degval(fidcs(t),v);
                end
            end
        elseif size(degval,1)==nfctrs_max
            % Discard rows exceeding the number of factors of this block
            degval = degval(1:nfctrs,:);
        elseif size(degval,1)~=nfctrs
            error("Row dimension of maximal degree array must match the number of factors of the block.")
        end
        % Convert to true monomial degrees
        degval(~fdep_j) = 0;
        degs{j} = cellfun(@(a)(0:a)',num2cell(degval),'UniformOutput',false);

    else
        % The actual monomial degrees are specified
        if size(degval,2)==N
            % Retain only relevant monomials
            degval = degval(:,is_dep);
        elseif size(degval,2)~=Nj
            error("Number of monomial vectors should match number of variables in terms of which the operator is defined.")
        end
        % Make sure monomials are specified for each factor
        if size(degval,1)==1
            % Same monomials for each of the factors
            degval = repmat(degval,nfctrs,1);
        elseif size(degval,1)==nfctrs_max
            % Discard monomials beyond the number of factors of the block
            degval = degval(1:nfctrs,:);
        elseif size(degval,1)~=nfctrs
            error("Number of monomial vectors should match number of factors in the tensor-PI operator.")
        end
        degval(~fdep_j) = {0};
        degs{j} = degval;
    end
end

end
% % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % %
