function [dg,nn] = ib_deg(G)
% [DG,NN] = IB_DEG(G) the largest monomial degree over the blocks of the
% 'opvar' G (any ZL or ZR exponent) and the number of nonzero stored
% coefficients.
%
% DB, 12/09/2026: Initial coding.
dg = 0;     nn = 0;
for i = 1:numel(G.C)
    b = G.C{i};
    if isempty(b),  continue,   end
    Zs = [b.ZL(:);b.ZR(:)];
    for k = 1:numel(Zs),    if ~isempty(Zs{k}),     dg = max(dg,max(Zs{k}(:)));     end,    end
    for k = 1:numel(b.params),  if ~isempty(b.params{k}),  nn = nn + nnz(b.params{k});  end,  end
end
end
