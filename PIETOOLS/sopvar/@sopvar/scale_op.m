function [P_new,norm_fac,var_map] = scale_op(P,varargin)
% [P_NEW,NORM_FAC,VAR_MAP] = SCALE_OP(P,VARS,DOM_NEW) poses the PI
% operator P (a 'sopvar' object) on a new domain, with each variable s_k
% in VARS on the interval DOM_NEW(k,:). With s_k = offset_k +
% scale_k*sbar_k the change of variables that maps the new interval onto
% the old one (get_var_map), and V the map
%
%       (V*u)(sbar) = u(offset + scale*sbar)
%
% on functions u of the spatial variables, P_NEW = V*P*inv(V), so that
% P_NEW*(V*u) = V*(P*u). In the kernels of P, s_k becomes offset_k +
% scale_k*sbar_k, and each integral along s_k gains the factor |scale_k|.
%
% INPUT (VARS, DOM_NEW as the inputs SEL, DOM_NEW, VAR_MAP_IN of
% get_var_map)
% - P:          q x p 'sopvar' object;
% - vars:       (optional) char, string, cellstr, or 'polynomial' array of
%               pvars (with nv elements), listing the names of the 
%               variables to rescale. Names that are not variables of P are
%               ignored. Defaults to all variables of P.
%               Or, with DOM_NEW omitted, a struct VAR_MAP, describing the
%               change of variables, s_k = offset(k) + scale(k)*sbar_k,
%               to be formed to vars{k}. This needs the fields vars,
%               offset, scale; its fields dom and dom_new, if present,
%               must agree with the interval of the variable in P and
%               with offset, scale, and dom_new is then used;
% - dom_new:    (optional) nv x 2 array, row k the new interval [c,d] of
%               variable k of VARS, or 1 x 2 array, the new interval of
%               every variable. The lower limit of the current interval
%               maps to c and the upper limit to d, so that d<c reverses
%               the direction of the variable (c~=d; see get_var_map).
%               With VARS omitted, a 1 x 2 array or an N x 2 array, row k
%               the new interval of variable k of the N variables of P in
%               sorted order, union(P.vars.out,P.vars.in).
%               Defaults to [-1,1], also when empty;
%
% OUTPUT
% - P_new:      q x p 'sopvar' object, with the variables and dimensions
%               of P, on the new domain. Where offset_k~=0, a monomial
%               s_k^e becomes a polynomial in sbar_k with all degrees up
%               to e, so ZL and ZR may gain lower degrees.
% - norm_fac:   struct with fields 'in' and 'out', the factor
%               prod_k |scale_k|^(-1/2) over the variables of P.vars.in
%               and of P.vars.out: ||V*u|| = norm_fac.in*||u|| for u in the
%               input
%               space of P, ||V*y|| = norm_fac.out*||y|| for y in the
%               output space. Hence
%               ||P_new|| = (norm_fac.out/norm_fac.in)*||P||;
% - var_map:    struct with the fields of the output of get_var_map, for
%               the variables of P in sorted order:
%       vars:   1 x N cellstr, the variables of P;
%       dom:    N x 2 array, the interval of each variable in P;
%    dom_new:   N x 2 array, the interval of each variable in P_new;
%     offset:   N x 1 array, offset_k, 0 for a variable not rescaled;
%      scale:   N x 1 array, scale_k, 1 for a variable not rescaled.
%
% NOTES
% - A variable of both P.vars.in and P.vars.out has one interval, so it is
%   rescaled on both sides. Variables keep their names.
% - The output operator is expressed in terms of the same variables names
%   as the input, only now defined on the desired intervals.
% - V does not preserve the L2 norm:
%   ||V*u|| = prod_k |scale_k|^(-1/2)*||u||
%   for u depending on the rescaled s_k. Hence P_NEW' is SCALE_OP(P')
%   times (NORM_FAC.out/NORM_FAC.in)^2. Products are preserved,
%   SCALE_OP(P*Q) = SCALE_OP(P)*SCALE_OP(Q).
%
% For support, contact M. Peet, Arizona State University at mpeet@asu.edu

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - scale_op (sopvar)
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

% % % Check the inputs
if ~isa(P,'sopvar')
    error("Operator must be specified as object of type 'sopvar'.")
end
% The variables of P, in sorted order, and the interval of each, of the
% output or else the input side (a shared variable has one interval)
vars_P = union(P.vars.out(:),P.vars.in(:));
nP = numel(vars_P);
dom_P = nan(nP,2);
[is_in,idcs] = ismember(vars_P,P.vars.in);
dom_P(is_in,:) = P.dom.in(idcs(is_in),:);
[is_out,idcs] = ismember(vars_P,P.vars.out);
dom_P(is_out,:) = P.dom.out(idcs(is_out),:);


% % % The change of variables s = offset + scale*sbar of each variable of
% % % P, from the inputs after P (get_var_map)
var_map = get_var_map(vars_P,dom_P,varargin{:});
% ... and of the output and input sides; ||V*u|| = prod_k
% |scale_k|^(-1/2)*||u||, over the variables u depends on
[~,idcs_out] = ismember(P.vars.out(:)',vars_P);
[~,idcs_in] = ismember(P.vars.in(:)',vars_P);
scale_out = reshape(var_map.scale(idcs_out),1,[]);     % rows, also for nP = 1
scale_in = reshape(var_map.scale(idcs_in),1,[]);
norm_fac = struct('in',prod(abs(scale_in))^(-1/2),'out',prod(abs(scale_out))^(-1/2));
if all(var_map.offset==0 & var_map.scale==1)
    P_new = P;
    return
end
dom = P.dom;
dom.out = var_map.dom_new(idcs_out,:);      dom.in = var_map.dom_new(idcs_in,:);


% % % Map the monomials, z(offset+scale*sbar) = T*z_new(sbar). A kernel
% % % (I_q kron ZL(s))'*C*(I_p kron ZR(s')) then has the coefficients
% % % (I_q kron TL')*C*(I_p kron TR) in the new monomials.
[TL,ZL] = kron_map(P.ZL,var_map.offset(idcs_out),scale_out);
[TR,ZR] = kron_map(P.ZR,var_map.offset(idcs_in),scale_in);
% ds_k = |scale_k|*dsbar_k in each integral along s_k: along each variable
% of S1 (input only), and along a variable of S3 (shared) in the cells
% with gamma_k = 2 or 3. The directions of the cells are S3 in sorted
% order.
[~,idcs_S3] = intersect(P.vars.in,P.vars.out);
is_S1 = true(1,numel(P.vars.in));   is_S1(idcs_S3) = false;
n3 = numel(idcs_S3);
scale_S3 = reshape(scale_in(idcs_S3),1,[]);     % a row, also for scalar scale_in
params = P.params;
gammas = gamma_of_cell(1:numel(params),n3);
facs = prod(abs(scale_in(is_S1)))*prod(abs(scale_S3).^(gammas>1),2);
TLq = kron(speye(P.dims(1)),TL.');
TRp = kron(speye(P.dims(2)),TR);
for t=1:numel(params)
    if numel(params{t})<=1 && nnz(params{t})==0
        continue        % [] or 0, a zero cell of any size
    end
    params{t} = facs(t)*(TLq*sparse(params{t})*TRp);
end
% With scale_k<0, sbar_k decreases in s_k: an integral from the lower
% limit to s_k becomes one from sbar_k to the upper limit,
% gamma_k = 2 <-> 3
is_flip = scale_S3<0;
if any(is_flip)
    perm = repmat({1:3},1,n3);
    perm(is_flip) = {[1,3,2]};
    params = params(perm{:});
end
P_new = sopvar(params,P.vars,ZL,ZR,dom,P.dims);

end
% % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % %



%% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %%
function [T,Z_new] = kron_map(Z,offset,scale)
% [T,Z_NEW] = KRON_MAP(Z,OFFSET,SCALE) returns exponents Z_NEW and a sparse
% array T with z(offset+scale*sbar) = T*z_new(sbar), for z and z_new the
% monomial bases ZL or ZR of a 'sopvar' object with the exponents Z and
% Z_NEW: the Kronecker product over the variables (the first outermost)
% of the monomials of each.
%
% INPUTS
% - Z:      1 x m cell, Z{j} the column of exponents of variable j;
% - offset, scale: m-element arrays, s_j = offset(j) + scale(j)*sbar_j;
%
% OUTPUTS
% - T:      prod_j numel(Z{j}) x prod_j numel(Z_new{j}) sparse array;
% - Z_new:  1 x m cell, Z_new{j} = Z{j} if offset(j)=0, otherwise
%           0:max(Z{j}).
T = 1;      Z_new = Z;
for j=1:numel(Z)
    Zj = full(Z{j}(:));     a = offset(j);      b = scale(j);
    nZ = numel(Zj);
    if a==0
        % (b*sbar)^e = b^e*sbar^e
        Tj = spdiags(b.^Zj,0,nZ,nZ);
        Z_new{j} = Zj;
    else
        % (a+b*sbar)^e = sum_{n<=e} nchoosek(e,n)*a^(e-n)*b^n*sbar^n
        Z_new{j} = (0:max([Zj;0]))';
        [E,N] = ndgrid(Zj,Z_new{j});
        is_term = N<=E;
        E = E(is_term);     N = N(is_term);
        binoms = abs(pascal(numel(Z_new{j}),1));   % binoms(e+1,n+1) = nchoosek(e,n)
        vals = binoms(sub2ind(size(binoms),E+1,N+1)).*a.^(E-N).*b.^N;
        [ridcs,cidcs] = find(is_term);
        Tj = sparse(ridcs,cidcs,vals,nZ,numel(Z_new{j}));
    end
    T = kron(T,Tj);
end
end
% % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % %
