function [P_new,norm_fac,var_map] = scale_op(P,varargin)
% [P_NEW,NORM_FAC,VAR_MAP] = SCALE_OP(P,VARS,DOM_NEW) poses the functional
% P (an 'intop' object) on a new domain, with each variable s_k in VARS on
% the interval DOM_NEW(k,:). With s_k = offset_k + scale_k*sbar_k the
% change of variables that maps the new interval onto the old one, and V
% the map
%
%       (V*v)(sbar) = v(offset + scale*sbar)
%
% on functions v of the copies of the spatial variables, each copy mapped
% as its variable, P_NEW = P*inv(V), so that P_NEW*(V*v) = P*v (the output
% is finite-dimensional). In the kernels, each copy of s_k becomes
% offset_k + scale_k*sbar_k, and each integral along a copy gains the
% factor |scale_k|; an evaluation at another copy (a Dirac delta) does
% not.
%
% INPUT
% - P:          m x n 'intop' object;
% - vars:       (optional) the names of the variables to rescale, or a
%               change of variables (a struct as the output VAR_MAP).
%               Defaults to all variables of P, those of P.vars.in;
% - dom_new:    (optional) the new interval of each variable in VARS. With
%               VARS omitted, of each variable of P.vars.in. Defaults to
%               [-1,1];
%
% OUTPUT
% - P_new:      m x n 'intop' object, with the variables, degrees and
%               decision variables of P, on the new domain. Where
%               offset_k~=0, a monomial in the copies of s_k becomes a
%               polynomial in them with all lower degrees, so Z.in may
%               gain monomials. For scale_k<0 the limits in intmat of the
%               copies of s_k are exchanged, the lower limit of the domain
%               (index 0) with the upper (index d_k+1);
% - norm_fac:   struct with fields 'in', the factor
%               prod_k |scale_k|^(-d_k/2) for d_k = P.deps.in(k) copies of
%               s_k (||V*v|| = norm_fac.in*||v||), and 'out', 1;
% - var_map:    struct with fields vars, dom and dom_new (the intervals of
%               s_k and sbar_k), offset and scale, the change of variables
%               of the variables P.vars.in.
%
% NOTES
% - The decision variables (the rows of the parameters) are not changed.

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - scale_op (intop)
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

if ~isa(P,'intop')
    error("Operator must be specified as object of type 'intop'.")
end
% The change of variables of each variable of P (get_var_map); for v
% depending on d_k copies of s_k, ||V*v|| = prod_k |scale_k|^(-d_k/2)*||v||
var_map = get_var_map(P.vars.in,P.dom.in,varargin{:});
scale_abs = reshape(abs(var_map.scale),1,[]);
ncopies = P.deps.in;
norm_fac = struct('in',prod(scale_abs.^(-ncopies/2)),'out',1);
if all(var_map.offset==0 & var_map.scale==1)
    P_new = P;
    return
end


% % % Map the monomials in the copies, z(offset+scale*sbar) =
% % % T*z_new(sbar), the first variable the outermost in the monomial
% % % index. A kernel params{t}*kron(I_n,z(s)) then has the coefficients
% % % params{t}*kron(I_n,T) in the new monomials.
N = numel(P.vars.in);
T = 1;      Zin = P.Z.in;
for k=1:N
    [Tk,Zin{k}] = mono_map(Zin{k},var_map.offset(k),var_map.scale(k));
    T = kron(T,Tk);
end
% ds = |scale_k|*dsbar for each copy of s_k integrated in a term, limits
% [p,r] with p~=r, so the factor of term (i1,...,iN) is the product over k
% of fac{k}(ik); direction 1 varies fastest in the linear index of params
intmat = P.intmat;
facs = 1;
for k=1:N
    nint_k = sum(intmat{k}(:,1:2:end)~=intmat{k}(:,2:2:end),2);
    facs = kron(scale_abs(k).^nint_k,facs);
end
params = P.params;
TRn = kron(speye(P.matdim(2)),T);
for t=1:numel(params)
    params{t} = facs(t)*(params{t}*TRn);
end
% With scale_k<0, sbar_k decreases in s_k: chi_[s_p,s_r](s_j) becomes
% chi_[sbar_r,sbar_p](sbar_j), and the lower limit of the domain (index 0)
% maps to the upper limit of the new one (index d_k+1), and vice versa
for k=find(reshape(var_map.scale,1,[])<0)
    sigma = [ncopies(k)+1,1:ncopies(k),0];      % sigma(p+1) for p = 0..d_k+1
    lims_lower = intmat{k}(:,1:2:end);      lims_upper = intmat{k}(:,2:2:end);
    intmat{k}(:,1:2:end) = sigma(lims_upper+1);
    intmat{k}(:,2:2:end) = sigma(lims_lower+1);
end
dom = P.dom;
dom.in = var_map.dom_new;
P_new = intop(params,intmat,P.vars,dom,struct('in',{Zin},'out',{P.Z.out}),P.Zd,true);

end



function [T,Z_new] = mono_map(Z,a,b)
% [T,Z_NEW] = MONO_MAP(Z,A,B) returns exponents Z_NEW and a sparse array T
% with z(a+b*sbar) = T*z_new(sbar), for z and z_new the monomials in the m
% copies of one variable with the exponents Z and Z_NEW, each copy mapped
% as s_j = a + b*sbar_j.
%
% INPUTS
% - Z:      nZ x m array of nonnegative integers, row i the exponents of
%           monomial i in the copies;
% - a, b:   real scalars, the offset and scale of the change of variables;
%
% OUTPUTS
% - T:      nZ x nZ_new sparse array;
% - Z_new:  nZ_new x m array, Z itself if a=0, otherwise the exponents
%           bounded by a row of Z, the first copy slowest.
Z = full(Z);
[nZ,m] = size(Z);
if a==0
    % (b*sbar)^e = b^|e|*sbar^e
    T = spdiags(b.^sum(Z,2),0,nZ,nZ);
    Z_new = Z;
    return
end
% (a+b*sbar_j)^e_j = sum_{n_j<=e_j} nchoosek(e_j,n_j)*a^(e_j-n_j)*b^n_j*
% sbar_j^n_j, in each copy: all exponents bounded by a row of Z
deg_max = max([Z;zeros(1,m)],[],1);
Z_new = zeros(1,0);
for j=1:m
    degs_j = (0:deg_max(j))';
    Z_new = [repelem(Z_new,numel(degs_j),1), repmat(degs_j,size(Z_new,1),1)];
end
is_below = false(size(Z_new,1),1);
for i=1:nZ
    is_below = is_below | all(Z_new<=Z(i,:),2);
end
Z_new = Z_new(is_below,:);
binoms = abs(pascal(max([deg_max,0])+1,1));     % binoms(e+1,n+1) = nchoosek(e,n)
ridcs = cell(nZ,1);     cidcs = cell(nZ,1);     vals = cell(nZ,1);
for i=1:nZ
    cidcs{i} = find(all(Z_new<=Z(i,:),2));
    E = repmat(Z(i,:),numel(cidcs{i}),1);   D = Z_new(cidcs{i},:);
    vals{i} = prod(binoms(sub2ind(size(binoms),E+1,D+1)).*a.^(E-D).*b.^D,2);
    ridcs{i} = i*ones(numel(cidcs{i}),1);
end
T = sparse(vertcat(ridcs{:},zeros(0,1)),vertcat(cidcs{:},zeros(0,1)),...
           vertcat(vals{:},zeros(0,1)),nZ,size(Z_new,1));
end
