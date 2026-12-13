function [P_new,norm_fac,var_map] = scale_op(P,varargin)
% [P_NEW,NORM_FAC,VAR_MAP] = SCALE_OP(P,VARS,DOM_NEW) poses the 'opvar'
% container P on a new domain, with each variable s_k in VARS on the
% interval DOM_NEW(k,:). With s_k = offset_k + scale_k*sbar_k the change
% of variables that maps the new interval onto the old one, and V the map
%
%       (V*u)(sbar) = u(offset + scale*sbar)
%
% on functions u of the spatial variables, P_NEW = V*P*inv(V): in the
% kernels of each block P.C{i,j}, s_k becomes offset_k + scale_k*sbar_k,
% and each integral along s_k gains the factor |scale_k|.
%
% INPUT
% - P:          M x N 'opvar' container;
% - vars:       (optional) char, string, cellstr or 'polynomial' array of
%               pvars, the names of the variables to rescale (names not in
%               P.vars are ignored), or, with DOM_NEW omitted, a change of
%               variables VAR_MAP: struct with fields vars, offset, scale
%               (and optionally dom, dom_new, which must agree with P.dom
%               and offset, scale), s_k = offset(k) + scale(k)*sbar_k for
%               variable vars{k}. Defaults to all variables of P, those of
%               P.vars;
% - dom_new:    (optional) ns x 2 array, the new interval [c,d] (c~=d) of
%               each of the ns variables in VARS, or 1 x 2 array, that of
%               every variable; d<c reverses the variable. With VARS
%               omitted, of each variable of P.vars. Defaults to [-1,1];
%
% OUTPUT
% - P_new:      'opvar' container, with the spaces and dimensions of P, on
%               the new domain; a zero block stays zero;
% - norm_fac:   struct with fields 'in' (N x 1 array) and 'out' (M x 1
%               array), element j the factor prod_k |scale_k|^(-1/2) over
%               the variables of input space j (P.space_in(j,:)), or of
%               output space j: ||V*u|| = norm_fac.in(j)*||u|| for u in
%               input space j;
% - var_map:    struct describing the change of variables, for the nv
%               variables P.vars: vars (1 x nv cellstr), dom and dom_new
%               (nv x 2 arrays, the intervals in P and in P_new), offset
%               and scale (nv x 1 arrays; 0 and 1 for a variable not
%               rescaled).
%
% For support, contact M. Peet, Arizona State University at mpeet@asu.edu

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - scale_op (opvar)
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
% DJ, 12/10/2026: Initial coding;

% Check the operator
if ~isa(P,'opvar')
    error("Operator must be specified as object of type 'opvar'.")
end
% The change of variables of each variable of the registry P.vars
var_map = get_var_map(P.vars,P.dom,varargin{:});
% ||V*u|| = prod_k |scale_k|^(-1/2)*||u||, over the variables of the space
% of u
scale_abs = reshape(abs(var_map.scale),1,[]);
norm_fac = struct('in',prod(scale_abs.^P.space_in,2).^(-1/2),...
                  'out',prod(scale_abs.^P.space_out,2).^(-1/2));
if all(var_map.offset==0 & var_map.scale==1)
    P_new = P;
    return
end

% Each block with the same map; a zero block [] stays zero
C = P.C;
for k=1:numel(C)
    if isa(C{k},'sopvar')
        C{k} = scale_op(C{k},var_map);
    end
end
% The container of the new blocks, on the new domain
meta = metadata(P);
meta.dom = var_map.dom_new;
P_new = opvar(C,meta);

end
