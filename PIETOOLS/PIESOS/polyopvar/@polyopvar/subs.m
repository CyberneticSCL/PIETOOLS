function fnew = subs(f,var,val)
% FNEW = SUBS(F,VAR,VAL) replaces the states, or the factors of the
% monomial, specified by VAR in the distributed polynomial F by the
% distributed polynomial or constant VAL, or renames states.
%
% INPUTS
% - f:      'polyopvar' object, f(x) = Kop*Z(x), not an adjoint;
% - var:    one of
%           - 'cellstr' or 'polyopvar' object of individual states, the
%             states to replace in all factors, e.g. subs(V,u,Top*x).
%             For a 'polyopvar' VAL, names that are not states of f are
%             ignored;
%           - array of integers, the positions in f.Z of the factors to
%             replace, for f with a single monomial. Factors that are
%             multipliers from R (zeros in Z) are counted, but cannot be
%             replaced;
% - val:    one of
%           - 'polyopvar' object, the polynomial
%               p(x)(s) = (Aop*x)(s) + (Bop*x^{o 2})(s) + ...,
%             with a row-block for each state or factor in VAR, in
%             order, on the function space of that state;
%           - 'double', 'polynomial' or 'dpvar' (without decision
%             variables) column vector, stacking constant values of the
%             states or factors in VAR, in order. A 'polynomial' may only
%             depend on the spatial variables of its state;
%           - 'cellstr' of new names, if VAR is a 'cellstr', renaming the
%             states;
%
% OUTPUTS
% - fnew:   'polyopvar' object, f with the substitution, e.g. for
%           Z(x) = x1^{o d1} o ... o xp^{o dp} and var = i <= d1,
%             fnew(x) = Kop*(x1^{o(i-1)} o p(x) o x1^{o(d1-i)} o ...
%                                       ... o xp^{o dp});
%
% NOTES
% - f may have several rows, each a functional ('intop') or a function
%   ('tensopvar', possibly with nested 'tensopvar' factors).
% - A constant replacing only some of the states in a monomial, e.g. x
%   in x*y, remains as a known factor (a multiplier from R, a zero in Z),
%   and the result is cleaned of zero coefficients, zero monomials and
%   unused states. A constant replacing all states in a monomial is not
%   supported if the output of f is a tensor product of its factors.
% - States renamed to the same name are merged, and must have the same
%   function space.
%

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - subs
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
% DJ, 11/24/2026: Initial coding;

if ~isa(f,'polyopvar')
    error("Input must be of type 'polyopvar'.")
end
if f.is_adjoint || (isa(var,'polyopvar') && var.is_adjoint) || (isa(val,'polyopvar') && val.is_adjoint)
    error("polyopvar:adjoint_not_supported","'subs' is not supported for adjoint 'polyopvar' objects (u'), see 'ctranspose'.")
end
if ~f.chkval
    f = initialize(f);
end

if isnumeric(val) || isa(val,'polynomial') || isa(val,'dpvar')
    % Substitution by a constant (function) rather than a polynomial
    fnew = subs_const(f,var,val);
elseif iscellstr(var) || isa(var,'polyopvar')
    % Substitution of a variable for a polynomial
    fnew = subs_var(f,var,val);
elseif isnumeric(var)
    % Substitution of a monomial factor for a polynomial
    fnew = subs_factor(f,var,val);
else
    error("Variables or factors to substitute must be expressed as 'polyopvar' or numeric array, respectively.")
end

end
% % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % %



%% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %%
function fnew = subs_var(f,var,val)
% FNEW = SUBS_VAR(F,VAR,VAL) replaces the states VAR of F by the
% row-blocks of the polynomial VAL, fnew = f|_{var=val}, or renames them
% if VAL is a 'cellstr' too.
%
% INPUTS
% - f:        'polyopvar' object;
% - var:      'cellstr' or 'polyopvar' object of individual states; names
%             that are not states of f are ignored;
% - val:      'polyopvar' object with a row-block per state in var, or
%             'cellstr' of new names;
%
% OUTPUTS
% - fnew:     'polyopvar' object, f with the substitution.

if iscellstr(var) && iscellstr(val)
    % Replace each of the variable names in 'var' by variable names 'val'
    [~,idcs1,idcs2] = intersect(f.varname,var(:));
    varname_new = f.varname(:);
    varname_new(idcs1) = val(idcs2);

    % Remove duplicate variables, canonicalizing to sorted order
    nvars_old = numel(f.varname);
    % varname_unique(idcs2)=varname_new
    [varname_new,~,idcs2] = unique(varname_new);
    f.varname = varname_new;
    % Move the function space of each state to its new position. States
    % renamed to the same name must live on the same space
    dims_new = zeros(numel(varname_new),1);
    depmat_new = zeros(numel(varname_new),size(f.depmat.in,2));
    dims_new(idcs2) = f.dims.in;
    depmat_new(idcs2,:) = f.depmat.in;
    if ~isequal(dims_new(idcs2),f.dims.in(:)) || ~isequal(depmat_new(idcs2,:)~=0,f.depmat.in~=0)
        error("States that are renamed to the same name must be defined on the same function space.")
    end
    f.dims.in = dims_new;
    f.depmat.in = cast(depmat_new,'like',f.depmat.in);
    idcs2 = [0; idcs2(:)];
    [ridcs,cidcs,vals] = find(f.Z);
    % Keep the zeros of Z
    f.Z = sparse(ridcs,cidcs,idcs2(vals+1),size(f.Z,1),size(f.Z,2));
    if numel(varname_new)<nvars_old
        % Monomials that coincide after merging states must be added
        f = combine_terms(f);
    end
    fnew = f;
    return
elseif isa(var,'polyopvar')
    % Extract the names of the variables to substitute
    [isa_pvar,var_names] = ispvar(var);
    if ~isa_pvar
        error("Variables to substitute should be specified as array of individual states.")
    elseif numel(var_names)~=numel(var.varname)
        error("Variables to substitute should be unique.")
    end
    var = var_names;
end

% Names that are not states of f are ignored, together with their rows
% of val
is_state = ismember(var(:),f.varname);
if ~all(is_state)
    if isa(val,'polyopvar')
        if numel(val.C.dims.out)~=numel(var)
            error("Number of rows of polynomial expression should match number of variables.")
        end
        val = val_rows(val,find(is_state));
    end
    var = var(is_state);
    if isempty(var)
        fnew = f;
        return
    end
end

% Express the functional and new expression in terms of the same state
% variables
fvarname = f.varname;
[f,val] = common_states(f,val);

% Determine for each of the variables in "var" which variable in f they
% correspond to
[fvarname,fvar_idcs] = intersect(f.varname,fvarname);
[~,var_idcs,idcs2] = intersect(fvarname,var(:));
var_idcs = fvar_idcs(var_idcs);

% Update order of val to match order of var_idcs
if ~isa(val,'polyopvar')
    error("New values of variables must be specified as object of type 'cellstr' or 'polyopvar'.")
end
if numel(val.C.dims.out)~=numel(var)
    error("Number of rows of polynomial expression should match number of variables.")
end
val = val_rows(val,idcs2);

% The function space of val must match that of the states replaced. Compare
% by variable name: the output variables of val may be a subset of those of
% f, if the states depend on some of the variables only
[depmat_val,is_in] = depmat_in_vars(val,f.vars.in);
depmat_val = logical(depmat_val);
if ~all(is_in) || ~isequal(f.dims.in(var_idcs),val.dims.out) ||...
        ~isequal(logical(f.depmat.in(var_idcs,:)),depmat_val)
    error("Output space of expression must match the function space of the variables.")
end

% Loop over each of the monomials in Z
fnew = 0;
Z = f.Z;
C = f.C;
for j=1:size(Z,1)
    % Extract term j of the polynomial
    f_j = f;
    f_j.Z = Z(j,:);
    f_j.C.ops = C.ops(:,j);
    f_j.C.dims.in = C.dims.in(j);
    f_j.C.depmat.in = C.depmat.in(j,:);
    % A column of the checked C is consistent: editing its fields unset
    % chkval
    f_j.C.chkval = true;
    % Determine which factors in the monomial correspond to variables to
    % substitute, including repeated factors
    [is_fctr,val_idcs] = ismember(full(Z(j,:)),var_idcs);
    fctrs = find(is_fctr);
    val_idcs = val_idcs(is_fctr);
    if isempty(fctrs)
        fnew = fnew+f_j;
        continue
    end
    % Substitute the factors for the desired expressions: one at a time if
    % val does not contain the states replaced
    if numel(fctrs)>1 && ~any(ismember(full(val.Z(:)),var_idcs))
        f_j = subs_fctrs(f_j,var_idcs,val);
    else
        f_j = subs_factor(f_j,fctrs,val_rows(val,val_idcs));
    end
    fnew = fnew + f_j;
end

end
% % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % %



%% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %%
function fnew = subs_fctrs(f,var_idcs,val)
% FNEW = SUBS_FCTRS(F,VAR_IDCS,VAL) replaces all factors of the single
% monomial of F that are states VAR_IDCS by the corresponding row-blocks
% of VAL, one factor at a time, for VAL not containing these states. The
% factors are found by their state, as combine_terms may reorder them.
%
% INPUTS
% - f:        'polyopvar' object with a single monomial;
% - var_idcs: array, the indices of the states to replace;
% - val:      'polyopvar' object, a row-block per state in var_idcs;
%
% OUTPUTS
% - fnew:     'polyopvar' object.

[is_fctr,val_idcs] = ismember(full(f.Z(1,:)),var_idcs);
j = find(is_fctr,1,'first');
if isempty(j)
    fnew = f;
    return
end
fnew = subs_factor(f,j,val_rows(val,val_idcs(j)));
% Substitute the remaining factors in each of the monomials of the result
frest = 0;
for k=1:size(fnew.Z,1)
    if all(cellfun(@isempty,fnew.C.ops(:,k)))
        continue
    end
    fk = fnew;
    fk.Z = fnew.Z(k,:);
    fk.C.ops = fnew.C.ops(:,k);
    fk.C.dims.in = fnew.C.dims.in(k);
    fk.C.depmat.in = fnew.C.depmat.in(k,:);
    fk.C.chkval = true;
    frest = frest + subs_fctrs(fk,var_idcs,val);
end
if isa(frest,'polyopvar')
    fnew = frest;
end
end
% % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % %



%% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %%
function fnew = subs_factor(f,fctr,val)
% FNEW = SUBS_FACTOR(F,FCTR,VAL) replaces the factors FCTR of the single
% monomial of F by the row-blocks of the polynomial VAL,
% fnew = f|_{f.Z(fctr)=val}.
%
% INPUTS
% - f:        'polyopvar' object with a single monomial (returned as is
%             if it has none);
% - fctr:     'double' array of unique positive integers, the positions
%             in f.Z of the factors to replace; multipliers from R (zeros
%             in f.Z) are counted, but cannot be replaced;
% - val:      'polyopvar' object, a row-block per factor in fctr;
%
% OUTPUTS
% - fnew:     'polyopvar' object.

if ~isa(fctr,'double') || any(round(abs(fctr))~=fctr) || any(fctr<1) || numel(unique(fctr))~=numel(fctr)
    error("Indices of factors to substitute must be specified as unique positive integers.")
end

% Make sure we are only substituting a single monomial
if size(f.Z,1)==0
    fnew = f;
    return
elseif size(f.Z,1)>1
    error("Substitution of individual factor in multiple monomials is not supported.")
end
% The monomial has nf factors: its degree, the number of nonzeros in Z
% (padded with zeros), and the multipliers from R at the other zeros of Z,
% if the operator has more factors
nf = num_factors(f);
zf = full(f.Z(1,:));        zf(end+1:nf) = 0;
if any(fctr>nf)
    error("Index of factor to substitute cannot exceed the number of factors in the monomial, i.e. its degree plus the multipliers from R.")
elseif any(zf(fctr)==0)
    error("Factors to substitute must be states, not multipliers from R (zeros in Z).")
end
% Constants are dealt with in subs_const
if ~isa(val,'polyopvar')
    error("Substitution of variables with non-'polyopvar' objects is currently not supported.")
end
if numel(fctr)~=numel(val.C.dims.out)
    error("Number of rows in the new expression must match number of factors to substitute.")
end

% Express the functional and new value in terms of the same variables
if ~isequal(f.varname,val.varname)
    [f,val] = common_states(f,val);
    % States of f may have been renumbered
    zf = full(f.Z(1,:));        zf(end+1:nf) = 0;
end

% Perform substitution of the monomial defining f:
%   f.Z = (I1 o ... o Id)(x1 o ... o xd),   val = val.C*val.Z
%   --> f.Z|_{xi=val} = (I1 o ... o I{i-1} o val.C o ... o Id)
%                           (x1 o ... o x{i-1} o val.Z o ... o xd)
%                     = Rop * Z
% A constant (degree-0) val stays as a factor, a multiplier from R (zero
% in Z)
Rop = 1;
% New monomials, each as long as its number of factors
Zrows = {zeros(1,0)};
for j=1:nf
    % Check whether factor j is substituted
    is_fctr_j = fctr==j;
    if any(is_fctr_j)
        % Factor j is replaced by val(j), which must live on the space of
        % factor j, compared by variable name as the output variables of
        % val_j may be a subset of those of f
        dim_j = f.dims.in(zf(j));
        depmat_j = logical(f.depmat.in(zf(j),:));
        val_j = val_rows(val,is_fctr_j);
        [Dval_j,is_in_j] = depmat_in_vars(val_j,f.vars.in);
        if val_j.dims.out~=dim_j || ~is_in_j || any(Dval_j~=depmat_j)
            error("Input function space of factor to substitute must match output space of new expression.")
        end
        % Take tensor product of the coefficients
        Rop = otimes(Rop,val_j.C,2);
        % Take tensor product of the monomials, giving each monomial of
        % val_j as many entries as it has factors (zeros for multipliers
        % from R)
        nval = size(val_j.Z,1);
        nfac_val = num_factors(val_j);
        Zval = cell(1,nval);
        for k=1:nval
            zk = full(val_j.Z(k,:));        zk(end+1:nfac_val(k)) = 0;
            Zval{k} = zk(1:nfac_val(k));
        end
        Zrows = reshape(cellfun(@(a,b) [a,b],repelem(Zrows,1,nval),repmat(Zval,1,numel(Zrows)),'UniformOutput',false),1,[]);
    elseif zf(j)==0
        % Factor j is a multiplier from R, retained as is: identity on R
        Rop = otimes(Rop,mat2tensopvar(1),2);
        Zrows = cellfun(@(a) [a,0],Zrows,'UniformOutput',false);
    else
        % Factor j is retained as is: identity on the space of the state
        % f.Z(j)
        dim_j = f.dims.in(zf(j));
        depmat_j = logical(f.depmat.in(zf(j),:));
        vars_in_j = f.vars.in(depmat_j);
        dom_in_j = f.dom.in(depmat_j,:);
        vars = struct('in',{vars_in_j},'out',{vars_in_j});
        dom = struct('in',{dom_in_j},'out',{dom_in_j});
        Iop_j = mat2tensopvar(eye(dim_j),vars,dom);
        % Take tensor product with the coefficients and monomials
        Rop = otimes(Rop,Iop_j,2);
        Zrows = cellfun(@(a) [a,zf(j)],Zrows,'UniformOutput',false);
    end
end
% Pad the monomials with zeros after the last factor. The zeros before it
% are the positions of multipliers from R, and must stay in place
Z = zeros(numel(Zrows),max([0,cellfun(@numel,Zrows)]));
for k=1:numel(Zrows)
    Z(k,1:numel(Zrows{k})) = Zrows{k};
end

% Replace the old monomial with the new polynomial
%   f.C * f.Z|_{xi=val} = f.C * Rop * Z = Kop * Z
fnew = f;
fnew.Z = Z;
fnew.C = f.C*Rop;
fnew = combine_terms(fnew);

% A constant term in val (such as the -1 in x.^2-1) gives the degree-0
% monomial an 'intop' coefficient without input variables, which just
% multiplies by its kernel Kc{1}. An 'intop' has no output variables, so
% Kc{1} does not depend on any spatial variable. Store Kc{1} as other
% constants are stored (see constant2polyopvar), as a 'dpvar' block or a
% 'tensopvar' multiplier, as only these can be added to a 'dpvar'
for k=find(~any(fnew.Z,2))'
    for i=1:size(fnew.C.ops,1)
        Kop = fnew.C.ops{i,k};
        if isa(Kop,'intop') && isempty(Kop.vars.in)
            Kc = Kop.kernels;
            if isa(Kc{1},'dpvar')
                fnew.C.ops{i,k} = Kc{1};
            else
                fnew.C.ops{i,k} = mat2tensopvar(Kc{1});
            end
        end
    end
end

end
% % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % %



function val = val_rows(val,idcs)
% VAL = VAL_ROWS(VAL,IDCS) returns the row-blocks IDCS of the polynomial
% VAL.
%
% INPUTS
% - val:      'polyopvar' object;
% - idcs:     array of indices, or logical mask, of row-blocks of val;
%
% OUTPUTS
% - val:      'polyopvar' object, the selected row-blocks.
val.C.ops = val.C.ops(idcs,:);
val.C.dims.out = val.C.dims.out(idcs);
val.C.depmat.out = val.C.depmat.out(idcs,:);
val.C.chkval = true;
val.dims.out = val.C.dims.out;
val.depmat.out = val.C.depmat.out;
end
% % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % %



function [D,is_in] = depmat_in_vars(val,vars)
% [D,IS_IN] = DEPMAT_IN_VARS(VAL,VARS) returns the degree D(i,j) of
% row-block i of the polynomial VAL in the variable VARS{j}, matching the
% variables by name. IS_IN(i) is false if row-block i depends on a
% variable not in VARS.
%
% INPUTS
% - val:      'polyopvar' object with nr row-blocks;
% - vars:     'cellstr' of variable names;
%
% OUTPUTS
% - D:        nr x numel(vars) array of degrees;
% - is_in:    nr x 1 logical array.
D = zeros(size(val.depmat.out,1),numel(vars));
[tf,loc] = ismember(val.vars.out,vars);
D(:,loc(tf)) = val.depmat.out(:,tf);
is_in = ~any(val.depmat.out(:,~tf)~=0,2);
end
% % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % %



%% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %%
function fnew = subs_const(f,var,val)
% FNEW = SUBS_CONST(F,VAR,VAL) replaces the states or factors VAR of F
% by the constant (function) VAL, applying the operators of F to VAL.
%
% INPUTS
% - f:      'polyopvar' object;
% - var:    'cellstr' or 'polyopvar' object of individual states of f, or
%           array of integers, the positions in f.Z of the factors to
%           replace, for f with a single monomial;
% - val:    'double', 'polynomial' or 'dpvar' (without decision
%           variables) column vector, stacking the values of the states
%           or factors in var, in order. A 'polynomial' may only depend on
%           the spatial variables of its state;
%
% OUTPUTS
% - fnew:   'polyopvar' object, f with the states or factors replaced;
%
% NOTES
% - A monomial in which all states are replaced becomes a constant term,
%   Kop*(val o ... o val); not supported if the output of f is a tensor
%   product of its factors.
% - In a monomial in which only some states are replaced, these remain as
%   multipliers from R (zeros in Z), mapping 1 to the constant function,
%   and the result is cleaned (clean_poly).

% Constants cannot depend on decision variables
if isa(val,'dpvar')
    if ~isempty(val.dvarname)
        error("Substitution by a constant depending on decision variables is not supported.")
    end
    % No decision variables: polynomial(dpvar) is not supported
    val = dpvar2poly(val);
end
if size(val,2)~=1
    error("Constants for substitution must be specified as column vector, stacking the values of all variables or factors to substitute.")
end
nZ = size(f.Z,1);
nfac = num_factors(f);          % number of factors of each monomial

% Determine for each monomial the values of its factors
%   Xcell{j}:   1 x nfac(j) cell with the values of the factors in
%               monomial j (the dummy input 1 for multipliers from R), or
%               empty if not all states in monomial j are substituted
%   Pcell{j}:   if only some of the states in monomial j are substituted,
%               1 x 2 cell with the positions in Z(j,:) of these factors,
%               and 1 x m cell with their values, otherwise empty
Xcell = cell(nZ,1);
Pcell = cell(nZ,1);
if isa(var,'polyopvar')
    [isa_pvar,var] = ispvar(var);
    if ~isa_pvar
        error("Variables to substitute should be specified as array of individual states.")
    end
end
if iscellstr(var)
    % Substitute states by name
    [is_state,state_idcs] = ismember(var(:),f.varname);
    if ~all(is_state)
        error("Variables to substitute by a constant must be states of the polynomial.")
    elseif numel(unique(state_idcs))~=numel(state_idcs)
        error("Variables to substitute should be unique.")
    end
    % Split val into the values of the states, by their dimensions
    dims = f.dims.in(state_idcs);
    if size(val,1)~=sum(dims)
        error("Number of rows of constant should match the sum of the dimensions of the variables to substitute.")
    end
    rows = [0;cumsum(dims(:))];
    vals_state = cell(numel(f.varname),1);
    for k=1:numel(state_idcs)
        vals_state{state_idcs(k)} = val(rows(k)+1:rows(k+1));
    end
    % Fill Xcell{j} if all states in monomial j are substituted, Pcell{j}
    % if only some are
    for j=1:nZ
        Zj = full(f.Z(j,f.Z(j,:)~=0));
        is_sub = reshape(~cellfun(@isempty,vals_state(Zj)),1,[]);
        if ~any(is_sub)
            continue
        elseif ~all(is_sub)
            zpos_j = find(f.Z(j,:));
            Pcell{j} = {zpos_j(is_sub), reshape(vals_state(Zj(is_sub)),1,[])};
            continue
        end
        Xcell{j} = num2cell(ones(1,nfac(j)));
        Xcell{j}(find(f.Z(j,:))) = vals_state(Zj);
    end
elseif isnumeric(var)
    % Substitute factors in the monomial by position
    if nZ~=1
        error("Substitution of individual factors is only supported for polynomials defined by a single monomial.")
    end
    % Factors by position in Z
    zj = full(f.Z(1,:));        zj(end+1:nfac(1)) = 0;
    Zj = zj(zj~=0);
    fctr = var(:)';
    if any(round(abs(fctr))~=fctr) || any(fctr<1) || any(fctr>numel(zj)) || numel(unique(fctr))~=numel(fctr)
        error("Indices of factors to substitute must be unique integers not exceeding the number of factors in the monomial, i.e. its degree plus the multipliers from R.")
    elseif any(zj(fctr)==0)
        error("Factors to substitute must be states, not multipliers from R (zeros in Z).")
    end
    dims = f.dims.in(zj(fctr));
    if size(val,1)~=sum(dims)
        error("Number of rows of constant should match the sum of the dimensions of the factors to substitute.")
    end
    rows = [0;cumsum(dims(:))];
    % Dummy input 1 for multipliers from R
    X = num2cell(ones(1,numel(zj)));
    for k=1:numel(fctr)
        X{fctr(k)} = val(rows(k)+1:rows(k+1));
    end
    if numel(fctr)==numel(Zj)
        Xcell{1} = X;
    else
        Pcell{1} = {fctr, X(fctr)};
    end
else
    error("Variables or factors to substitute must be expressed as 'cellstr' or 'polyopvar', or numeric array, respectively.")
end

% Nothing to do if no monomials are affected
sub_idcs = find(~cellfun(@isempty,Xcell))';
part_idcs = find(~cellfun(@isempty,Pcell))';
if isempty(sub_idcs) && isempty(part_idcs)
    fnew = f;
    return
end

% Monomials in which only some of the states are replaced: each factor
% replaced stays in the operator, as a multiplier from R mapping the dummy
% input 1 to the constant. All factors of the monomial at once: subs_factor
% may compact or reorder the monomial, so that positions in f.Z would point
% at other factors after a first substitution
fpart = 0;
for j=part_idcs
    f_j = f;
    f_j.Z = f.Z(j,:);
    f_j.C.ops = f.C.ops(:,j);
    f_j.C.dims.in = f.C.dims.in(j);
    f_j.C.depmat.in = f.C.depmat.in(j,:);
    f_j.C.chkval = true;
    zj = full(f.Z(j,:));
    gcell = cell(numel(Pcell{j}{1}),1);
    for k=1:numel(Pcell{j}{1})
        pos = Pcell{j}{1}(k);       Yk = Pcell{j}{2}{k};
        % A constant function may only depend on the variables of the state
        deps = logical(f.depmat.in(zj(pos),:));
        if isa(Yk,'polynomial') && ~all(ismember(Yk.varname,f.vars.in(deps)))
            error("Polynomials for substitution may only be expressed in terms of the spatial variables of the variable they replace.")
        end
        % The constant function as degree-0 polyopvar, a multiplier from R
        % to the function space of the state (states left empty:
        % determined by 'initialize')
        vars = struct('in',{cell(1,0)},'out',{f.vars.in(deps)});
        dom = struct('in',zeros(0,2),'out',f.dom.in(deps,:));
        g = polyopvar();
        g.varname = cell(0,1);
        g.Z = sparse(1,0);
        g.C = tensopmat(mat2tensopvar(Yk,vars,dom));
        gcell{k} = initialize(g);
    end
    f_j = subs_factor(f_j,Pcell{j}{1},vertcat(gcell{:}));
    fpart = fpart + f_j;
end

% Monomials in which all states are replaced
if isempty(sub_idcs)
    g0 = 0;
else
    if any(any(f.depmat.out>1))
        error("Substitution of a constant in a polynomial function whose output is a tensor product of its factors is not supported.")
    end
    % Apply the operators acting on the substituted monomials to the
    % constants,
    %   Kop_j*(val_1 o ... o val_d),
    % for each row i of operators separately, as rows may depend on
    % different output variables
    nr = size(f.C.ops,1);
    Yrows = cell(nr,1);
    for j=sub_idcs
        Zj = full(f.Z(j,f.Z(j,:)~=0));
        % A functional of degree d>1 acts on the tensor product of the d
        % values (apply_op of 'intop')
        zpos = find(f.Z(j,:));          % positions of the states in Z
        for k=1:numel(Zj)
            % A constant function may only depend on the variables of the
            % state
            if isa(Xcell{j}{zpos(k)},'polynomial') && ~all(ismember(Xcell{j}{zpos(k)}.varname,f.vars.in(logical(f.depmat.in(Zj(k),:)))))
                error("Polynomials for substitution may only be expressed in terms of the spatial variables of the variable they replace.")
            end
        end
        % The variables of the state of each factor (none for a multiplier 
        % from R), as a value constant in a variable of its state still 
        % takes a copy of that variable in the functional
        vars_j = repmat({cell(1,0)},1,numel(Xcell{j}));
        for k=1:numel(Zj)
            vars_j{zpos(k)} = f.vars.in(logical(f.depmat.in(Zj(k),:)));
        end
        for i=1:nr
            % Extract the operator in row i acting on monomial j
            Cij = f.C;
            Cij.ops = f.C.ops(i,j);
            Cij.dims.in = f.C.dims.in(j);
            Cij.depmat.in = f.C.depmat.in(j,:);
            Cij.dims.out = f.C.dims.out(i);
            Cij.depmat.out = f.C.depmat.out(i,:);
            Cij.chkval = true;
            if isempty(Yrows{i})
                Yrows{i} = apply_op(Cij,Xcell(j),{vars_j});
            else
                Yrows{i} = Yrows{i} + apply_op(Cij,Xcell(j),{vars_j});
            end
        end
    end

    % Declare the resulting constant (degree-0) term, mapping the dummy
    % input 1 to Y, which is a function of the same output variables as f,
    % row by row
    Gcell = cell(nr,1);
    % The only copy of each variable, and its bare name
    names_cp = get_tensorvars(f.vars.out,1,'full');
    names_bare = get_tensorvars(f.vars.out,1,{'bare','full'});
    for i=1:nr
        Y = Yrows{i};
        if isa(Y,'double')
            % Empty operators (zero) give a scalar double; expand to the
            % size of row i
            Y = polynomial(Y.*ones(f.C.dims.out(i),1));
        end
        % apply_op of 'tensopvar' renames the output variables s to s_1 for
        % operators with a Kronecker (otype(1)=2) output; as the output
        % depends at most linearly on each variable (depmat.out<=1),
        % rename them back
        for k=1:numel(f.vars.out)
            Y.varname(strcmp(Y.varname,names_cp{k})) = names_bare(k);
        end
        % Output variables on which row i depends
        if isempty(f.vars.out)
            is_out_i = false(1,0);
        else
            is_out_i = logical(f.depmat.out(i,:));
        end
        vars = struct('in',{cell(1,0)},'out',{f.vars.out(is_out_i)});
        dom = struct('in',zeros(0,2),'out',f.dom.out(is_out_i,:));
        if isa(Y,'dpvar')
            % Coefficients with decision variables: a 'dpvar' block acting
            % on R
            Gcell{i} = Y;
        else
            Gcell{i} = mat2tensopvar(Y,vars,dom);
        end
    end
    g0 = polyopvar();
    g0.Z = sparse(1,0);
    if any(cellfun(@(G) isa(G,'dpvar'),Gcell))
        % The domains of the variables of 'dpvar' blocks
        g0.C = tensopmat(Gcell,struct('in',{cell(1,0)},'out',{f.vars.out}),struct('in',zeros(0,2),'out',f.dom.out));
    else
        g0.C = tensopmat(Gcell);
    end
    % No states: input spaces determined by 'initialize'
    g0.varname = cell(0,1);
    g0 = initialize(g0);
end

% Add the remaining monomials, which are not affected by the substitution
is_kept = cellfun(@isempty,Xcell) & cellfun(@isempty,Pcell);
fnew = g0 + fpart;
if any(is_kept)
    frest = f;
    frest.Z = f.Z(is_kept,:);
    frest.C.ops = f.C.ops(:,is_kept);
    frest.C.dims.in = f.C.dims.in(is_kept);
    frest.C.depmat.in = f.C.depmat.in(is_kept,:);
    frest.C.chkval = true;
    fnew = frest + fnew;
end

% After partial substitution, clean the result, which first combines the
% consecutive factors that are now multipliers from R (combine_factors)
if ~isempty(part_idcs)
    fnew = clean_poly(fnew);
end

end
% % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % %
