function [ZL,ZR] = space2basis(dims,vars,dom,depmat)
% [ZL,ZR] = SPACE2BASIS(DIMS,VARS,DOM,DEPMAT) returns, for the tests, the
% function spaces DIMS, VARS, DOM, DEPMAT as the bases of distributed
% monomials ('polyopvar') that piesos_quadopvar, piesos_poslpivar,
% piesos_lpivar and monopmat take: the states x_i of sizes DIMS(i), with
% DEPMAT(i,j) copies of variable VARS{j}, i.e. the monomials x_i o ... o x_i
% of di = max(DEPMAT(i,:)) factors (1 if this is 0), one per state, named
% x_0001, x_0002, ... so that they keep their order. A basis has its
% variables sorted, and only those on which some state depends: VARS must
% be sorted, so that the degs and opts of a case refer to the same order.
%
% INPUTS
% - dims, vars, dom, depmat: q x 1 array, 1 x N cellstr (sorted), N x 2
%           array and q x N array of numbers of copies; or structs with
%           fields L (alias out) and R (alias in), a single field or an
%           array being used for both;
%
% OUTPUTS
% - ZL, ZR: q x 1 'polyopvar' objects, the bases of the left (L, out) and
%           right (R, in) space;
%
% DJ (CC), 11/28/2026: Initial coding;

[dL,dR] = split_LR(dims);       [vL,vR] = split_LR(vars);
[mL,mR] = split_LR(dom);        [pL,pR] = split_LR(depmat);
ZL = one_space(dL,vL,mL,pL);
ZR = one_space(dR,vR,mR,pR);
end



function Z = one_space(dims,vars,dom,depmat)
% Z = ONE_SPACE(DIMS,VARS,DOM,DEPMAT) returns the basis of one space: a
% monomial x_i o ... o x_i per state, its number of factors the largest
% number of copies in its row of DEPMAT (1 if 0).
%
% INPUTS
% - dims, vars, dom, depmat: as in SPACE2BASIS, for one space;
%
% OUTPUTS
% - Z:      q x 1 'polyopvar' object;
if ~issorted(vars)
    error('space2basis: the variables must be sorted, as in a basis.')
end
q = numel(dims);
nfac = max([double(depmat),ones(q,1)],[],2);
names = arrayfun(@(i) sprintf('x_%04d',i),(1:q)','UniformOutput',false);
vartab = polyopvar(names,dims(:),vars,dom,depmat>0);
Z = [];
for i=1:q
    x_i = vartab{i,:};
    Z_i = x_i;
    for k=2:nfac(i)
        Z_i = otimes(Z_i,x_i,2);
    end
    Z = [Z;Z_i];                                                            %#ok<AGROW> one per state
end
end



function [xL,xR] = split_LR(x)
% [XL,XR] = SPLIT_LR(X) returns the left (field L, alias out) and right
% (field R, alias in) value of X: a struct with only one of them, or an
% array, gives the same value for both.
%
% INPUTS
% - x:      array or cell, or struct with fields L/out and/or R/in;
%
% OUTPUTS
% - xL, xR: the values for the left and the right space;
if isstruct(x) && any(isfield(x,{'L','out','R','in'}))
    fL = intersect({'L','out'},fieldnames(x));
    fR = intersect({'R','in'},fieldnames(x));
    if isempty(fL)
        fL = fR;
    end
    if isempty(fR)
        fR = fL;
    end
    xL = x.(fL{1});     xR = x.(fR{1});
else
    xL = x;     xR = x;
end
end
