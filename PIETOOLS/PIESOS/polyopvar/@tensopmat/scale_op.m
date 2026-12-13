function [P_new,norm_fac,var_map] = scale_op(P,varargin)
% [P_NEW,NORM_FAC,VAR_MAP] = SCALE_OP(P,VARS,DOM_NEW) poses the block
% matrix P (a 'tensopmat' object) of tensor-PI operators on a new domain,
% with each variable s_k in VARS on the interval DOM_NEW(k,:). With s_k =
% offset_k + scale_k*sbar_k the change of variables that maps the new
% interval onto the old one, and V the map
%
%       (V*u)(sbar) = u(offset + scale*sbar)
%
% on functions u of the spatial variables, in every copy of each, P_NEW =
% V*P*inv(V): each block is rescaled with the same map, a 'tensopvar' (or
% 'intop') block by its own SCALE_OP, and a block M(s) acting on R
% ('polynomial' or 'dpvar') becomes M(offset + scale*sbar).
%
% INPUT
% - P:          p x d blocks 'tensopmat' object;
% - vars:       (optional) the names of the variables to rescale, or a
%               change of variables (a struct as the output VAR_MAP).
%               Defaults to all variables of P, the union of P.vars.in and
%               P.vars.out;
% - dom_new:    (optional) the new interval of each variable in VARS. With
%               VARS omitted, of each variable of P in sorted order.
%               Defaults to [-1,1];
%
% OUTPUT
% - P_new:      'tensopmat' object, with the variables and dimensions of
%               P, on the new domain; zero blocks and blocks of type
%               'double' are unchanged;
% - norm_fac:   struct with fields 'in' (d x 1 array) and 'out' (p x 1
%               array), element j the factor prod_k |scale_k|^(-d_k/2) over
%               the input variables of column-block j, for
%               d_k = P.depmat.in(j,k) copies of s_k (likewise for the
%               row-blocks): ||V*u|| = norm_fac.in(j)*||u|| for u in the
%               input space of column-block j;
% - var_map:    struct with fields vars, dom and dom_new (the intervals of
%               s_k and sbar_k), offset and scale, the change of variables
%               of the variables of P in sorted order.

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - scale_op (tensopmat)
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

if ~isa(P,'tensopmat')
    error("Operator must be specified as object of type 'tensopmat'.")
end
if ~P.chkval
    P = initialize(P);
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
norm_fac = struct('in',prod(scale_in.^(-P.depmat.in/2),2),...
                  'out',prod(scale_out.^(-P.depmat.out/2),2));
if all(var_map.offset==0 & var_map.scale==1)
    P_new = P;
    return
end

% Each block with the same map; zero blocks and constants are unchanged
ops = P.ops;
for k=1:numel(ops)
    if isa(ops{k},'tensopvar') || isa(ops{k},'intop')
        ops{k} = scale_op(ops{k},var_map);
    elseif isa(ops{k},'polynomial') || isa(ops{k},'dpvar')
        ops{k} = subs_map(ops{k},var_map);
    end
end
% The stored spaces also serve blocks acting on R and columns without
% blocks; without blocks, initialize would lose them
P.dom.in = var_map.dom_new(idcs_in,:);
P.dom.out = var_map.dom_new(idcs_out,:);
if ~isempty(ops)
    P.ops = ops;
    P = initialize(P);
end
P_new = P;

end



function M = subs_map(M,var_map)
% M = SUBS_MAP(M,VAR_MAP) returns M(offset + scale*sbar) for the function
% M(s), substituting s_k = offset_k + scale_k*sbar_k for each variable of
% VAR_MAP in M that changes.
%
% INPUTS
% - M:          'polynomial' or 'dpvar' array;
% - var_map:    struct of the change of variables, with fields vars,
%               offset and scale;
%
% OUTPUTS
% - M:          array of the same class and size, in the same variables.
[is_var,idcs] = ismember(M.varname,var_map.vars);
idcs = idcs(is_var);
is_changed = var_map.offset(idcs)~=0 | var_map.scale(idcs)~=1;
if any(is_changed)
    names = M.varname(is_var);      names = names(is_changed);
    idcs = idcs(is_changed);
    M = subs(M,names(:),var_map.offset(idcs)+diag(var_map.scale(idcs))*polynomial(names(:)));
end
end
