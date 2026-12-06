function [PIEu,err] = ds_unitpie(PIE)
% [PIEU,ERR] = DS_UNITPIE(PIE) the PIE posed on the unit box: every
% operator X of PIE replaced by U*X*U', U the unitary change of variables
% from L2 of PIE.dom onto L2 of [0,1]^nv, (Ux)(xi) = prod_k sqrt(L_k)
% x(a_k + L_k xi_k), the identity on the finite-dimensional components
% (RESCALE_DOM of PIETOOLS_positivity, through DS_POS). For the PIE
%   T x_t = A x + B1 w,  z = C1 x + D11 w,
% the pair (U T U', U A U') has the spectrum of (T,A), and U B1, C1 U' give
% the transfer function of (T,A,B1,C1,D11); the LPIs of the stability and
% gain executives on PIEU are those on PIE with every operator variable P
% replaced by U P U', so their feasibility in exact arithmetic is unchanged
% (polynomial degrees are kept by the affine map). The certificate on PIE
% is U'*P*U (RESCALE_DOM back to PIE.dom).
% ERR: struct, per operator the bound of RESCALE_DOM on the operator norm
% of the rounding of the new coefficients.
% Prototype for the record cleaning/private/domain_scaling_1203; not a
% toolbox function. MMP, 12/03/2026.
nv = size(PIE.dom,1);   unit = repmat([0 1],nv,1);
PIEu = PIE;     err = struct();
for f = {'T','Tw','Tu','A','Bw','Bu','Cz','Cy','Dzw','Dzu','Dyw','Dyu','K','Kw','Ku'}
    X = PIE.(f{1});
    if ~isa(X,'opvar') || isempty(X.vars),  continue,   end     % no L2 component
    [PIEu.(f{1}),err.(f{1})] = ds_pos('rescale_dom',X,unit);
end
PIEu.dom = unit;
end
