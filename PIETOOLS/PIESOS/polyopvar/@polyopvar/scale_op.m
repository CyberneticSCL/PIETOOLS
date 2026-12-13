function [P_new,norm_fac,var_map] = scale_op(P,varargin)
% [P_NEW,NORM_FAC,VAR_MAP] = SCALE_OP(P,VARS,DOM_NEW) poses the
% distributed polynomial P(x) = C*Z(x) (a 'polyopvar' object) on a new
% domain, with each variable s_k in VARS on the interval DOM_NEW(k,:). With
% s_k = offset_k + scale_k*sbar_k the change of variables that maps the new
% interval onto the old one, and V the map
%
%       (V*u)(sbar) = u(offset + scale*sbar)
%
% on functions u of the spatial variables, in every copy of each,
% P_NEW(x) = V*P(inv(V)*x): with x replaced by V*x, P_NEW(V*x) = V*P(x).
% V maps a product of states to the product of their images, so that
% Z(inv(V)*x) = inv(V)*Z(x), and P_NEW = (V*C*inv(V))*Z: the operators C
% are rescaled by SCALE_OP of 'tensopmat', with the same map. A polynomial
% without output variables (a functional) has P_NEW(V*x) = P(x).
%
% INPUT
% - P:          'polyopvar' object, not an adjoint;
% - vars:       (optional) the names of the variables to rescale, or a
%               change of variables (a struct as the output VAR_MAP).
%               Defaults to all variables of P, the union of P.vars.in and
%               P.vars.out;
% - dom_new:    (optional) the new interval of each variable in VARS. With
%               VARS omitted, of each variable of P in sorted order.
%               Defaults to [-1,1];
%
% OUTPUT
% - P_new:      'polyopvar' object, with the states, monomials, variables
%               and dimensions of P, on the new domain;
% - norm_fac:   struct with fields 'in' (p x 1 array), element i the factor
%               prod_k |scale_k|^(-1/2) over the variables of state x_i
%               (P.depmat.in(i,:)), and 'out' (nr x 1 array), element i the
%               factor prod_k |scale_k|^(-d_k/2) for d_k =
%               P.depmat.out(i,k) copies of s_k in row-block i:
%               ||V*x_i|| = norm_fac.in(i)*||x_i||;
% - var_map:    struct with fields vars, dom and dom_new (the intervals of
%               s_k and sbar_k), offset and scale, the change of variables
%               of the variables of P in sorted order.
%
% NOTES
% - An adjoint U'*W is not supported: its product with V is an inner
%   product over the output variables of both U and V, so that its
%   Jacobian depends on V. Rescale U, W and V instead: then
%   (Ubar'*Wbar)*Vbar = prod_k |scale_k|^(-1)*(U'*W)*V, over the output
%   variables integrated.

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - scale_op (polyopvar)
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

if ~isa(P,'polyopvar')
    error("Operator must be specified as object of type 'polyopvar'.")
elseif P.is_adjoint
    error("An adjoint U'*W cannot be rescaled on its own, as its product with V integrates over the output variables of both U and V. Rescale U, the weight W and V instead.")
end
if ~P.chkval
    P = initialize(P);
end
% The variables of P, in sorted order, and the interval of each, of the
% output or else the input side (a variable of both has one interval)
vars_P = union(P.vars.out(:),P.vars.in(:));
dom_P = nan(numel(vars_P),2);
[is_in,idcs] = ismember(vars_P,P.vars.in);
dom_P(is_in,:) = P.dom.in(idcs(is_in),:);
[is_out,idcs] = ismember(vars_P,P.vars.out);
dom_P(is_out,:) = P.dom.out(idcs(is_out),:);

% The change of variables of each variable of P (get_var_map); for u
% depending on d_k copies of s_k, ||V*u|| = prod_k |scale_k|^(-d_k/2)*||u||
var_map = get_var_map(vars_P,dom_P,varargin{:});
[~,idcs_in] = ismember(P.vars.in,vars_P);
[~,idcs_out] = ismember(P.vars.out,vars_P);
scale_in = reshape(abs(var_map.scale(idcs_in)),1,[]);
scale_out = reshape(abs(var_map.scale(idcs_out)),1,[]);
norm_fac = struct('in',prod(scale_in.^(-double(P.depmat.in)/2),2),...
                  'out',prod(scale_out.^(-P.depmat.out/2),2));
if all(var_map.offset==0 & var_map.scale==1)
    P_new = P;
    return
end

% The operators with the same map (set.C takes the output space from
% them), and the domains of the states, also of variables that no monomial
% involves
P.C = scale_op(P.C,var_map);
if ~isempty(idcs_in)
    P.dom.in = var_map.dom_new(idcs_in,:);
end
P_new = initialize(P);

end
