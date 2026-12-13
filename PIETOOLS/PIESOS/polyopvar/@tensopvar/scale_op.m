function [P_new,norm_fac,var_map] = scale_op(P,varargin)
% [P_NEW,NORM_FAC,VAR_MAP] = SCALE_OP(P,VARS,DOM_NEW) poses the tensor-PI
% operator P (a 'tensopvar' object) on a new domain, with each variable
% s_k in VARS on the interval DOM_NEW(k,:). With s_k = offset_k +
% scale_k*sbar_k the change of variables that maps the new interval onto
% the old one, and V the map
%
%       (V*u)(sbar) = u(offset + scale*sbar)
%
% on functions u of the spatial variables, in every copy of each, P_NEW =
% V*P*inv(V). V maps a tensor or pointwise product of functions to the
% product of their images, so each factor P.ops{i,j} is rescaled by its
% own SCALE_OP ('sopvar', 'intop', or 'tensopvar' for a nested factor),
% with the same map.
%
% INPUT
% - P:          'tensopvar' object;
% - vars:       (optional) the names of the variables to rescale, or a
%               change of variables (a struct as the output VAR_MAP).
%               Defaults to all variables of P, the union of P.vars.in and
%               P.vars.out;
% - dom_new:    (optional) the new interval of each variable in VARS. With
%               VARS omitted, of each variable of P in sorted order.
%               Defaults to [-1,1];
%
% OUTPUT
% - P_new:      'tensopvar' object, with the variables, dimensions and
%               otype of P, on the new domain;
% - norm_fac:   struct with fields 'in' and 'out', the factor
%               prod_k |scale_k|^(-d_k/2) over the input (output)
%               variables, for d_k = P.deps.in(k) (P.deps.out(k)) copies of
%               s_k: ||V*u|| = norm_fac.in*||u|| for u in the input space
%               of P;
% - var_map:    struct with fields vars, dom and dom_new (the intervals of
%               s_k and sbar_k), offset and scale, the change of variables
%               of the variables of P in sorted order.

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - scale_op (tensopvar)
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

if ~isa(P,'tensopvar')
    error("Operator must be specified as object of type 'tensopvar'.")
end
% The variables of P, in sorted order, and the interval of each, of the
% output or else the input side (a shared variable has one interval)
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
norm_fac = struct('in',prod(scale_in.^(-P.deps.in/2)),...
                  'out',prod(scale_out.^(-P.deps.out/2)));
if all(var_map.offset==0 & var_map.scale==1)
    P_new = P;
    return
end

% Each factor with the same map, then the spaces from the factors
ops = P.ops;
for k=1:numel(ops)
    ops{k} = scale_op(ops{k},var_map);
end
P.ops = ops;
P_new = initialize(P);

end
