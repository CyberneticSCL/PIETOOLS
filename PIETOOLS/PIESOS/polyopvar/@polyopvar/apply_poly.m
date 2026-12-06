function Y = apply_poly(P,xvals)
% Y = APPLY_POLY(P,XVALS) evaluates the distributed polynomial P at the
% state values XVALS, returning P(x) = C*Z(x).
%
% INPUTS
% - P:      m x 1 'polyopvar' object, not an adjoint;
% - xvals:  p x 1 'cell', with xvals{i} the value of state P.varname{i},
%           a P.dims.in(i) x 1 'double', 'polynomial' or 'dpvar' (without
%           decision variables) array. A 'polynomial' value may depend
%           only on the spatial variables of its state. States with an
%           empty entry, or beyond numel(xvals), are not substituted, and
%           must not appear in P;
%
% OUTPUTS
% - Y:      m x 1 'polynomial' (or 'dpvar') array, the value P(x), a
%           function of the output variables of P;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - apply_poly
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

if ~isa(P,'polyopvar')
    error("First argument must be of type 'polyopvar'.")
end
if P.is_adjoint
    error("polyopvar:adjoint_not_supported","'apply_poly' is not supported for adjoint 'polyopvar' objects (u'), see 'ctranspose'.")
end
if ~P.chkval
    P = initialize(P);
end

% Replace the states by their values: stack the values of the states that
% are given
nstates = numel(P.varname);
xvals = xvals(:);
xvals(end+1:nstates) = {[]};
xvals = xvals(1:nstates);
has_val = ~cellfun(@isempty,xvals);
% Every state in a monomial needs a value, also for a tensor-product output
% (applied directly below); a value may not depend on decision variables
if any(~has_val(nonzeros(P.Z)))
    error("Values must be specified for all states appearing in the polynomial.")
elseif any(cellfun(@(a) isa(a,'dpvar') && ~isempty(a.dvarname),xvals))
    error("State values cannot depend on decision variables.")
end
if any(any(P.depmat.out>1))
    % An output that is a tensor product of its factors, a function of
    % several copies of a variable (s_1,s_2,...), cannot be represented by
    % the constant polyopvar that subs returns: apply the operators to the
    % values directly.
    Z = full(P.Z);
    nfac = max(num_factors(P),1);
    Xcell = cell(1,size(Z,1));
    Dcell = cell(1,size(Z,1));
    for k=1:size(Z,1)
        % Multipliers from R take the dummy input 1
        Xk = num2cell(ones(1,nfac(k)));
        Xk(find(Z(k,:))) = reshape(xvals(Z(k,Z(k,:)~=0)),1,[]);
        Xcell{k} = Xk;
        % The variables of the state of each factor, which its value need
        % not depend on
        Dk = repmat({cell(1,0)},1,nfac(k));
        Dk(find(Z(k,:))) = arrayfun(@(z) P.vars.in(logical(P.depmat.in(z,:))),Z(k,Z(k,:)~=0),'UniformOutput',false);
        Dcell{k} = Dk;
    end
    Y = apply_op(P.C,Xcell,Dcell);
    return
end
if any(has_val)
    vals = xvals(has_val);
    if ~any(cellfun(@(a) isa(a,'dpvar'),vals))
        vals = cellfun(@polynomial,vals,'UniformOutput',false);
    end
    P = subs(P,P.varname(has_val),vertcat(vals{:}));
end
if any(any(P.Z))
    error("Values must be specified for all states appearing in the polynomial.")
end

% Read off the constant: each factor of each monomial is a multiplier
% from R, taking the dummy input 1
nfac = max(num_factors(P),1);
Xcell = cell(1,size(P.Z,1));
for k=1:numel(Xcell)
    Xcell{k} = num2cell(ones(1,nfac(k)));
end
Y = apply_op(P.C,Xcell);
% apply_op renames output variables s to s_1 for operators with a Kronecker
% (otype(1)=2) output; as depmat.out<=1 here, rename them back,
% as subs_const does, so that the result is in the same variables with
% or without the substitution
if isa(Y,'polynomial')
    % The only copy of each variable, and its bare name
    names_cp = get_tensorvars(P.vars.out,1,'full');
    names_bare = get_tensorvars(P.vars.out,1,{'bare','full'});
    for k=1:numel(P.vars.out)
        Y.varname(strcmp(Y.varname,names_cp{k})) = names_bare(k);
    end
end

end
