function L = lift_s1(P,doms1)
% L = LIFT_S1(P,DOMS1): the numeric 'opvar' container P over a registry
% without s1, lifted to one with s1 (domain DOMS1) as a multiplier direction
% on every space: L = I_{s1} (x) P. Each block gains s1 as a shared variable
% (first in sorted order, so direction 1, the fastest in the gamma index):
% its old cell gamma moves to (1,gamma), every cell with gamma_{s1} = 2, 3
% is zero, and the s1 basis is the single monomial of degree 0 on both
% sides, which leaves the Kronecker order of the coefficients unchanged.
% Diagnostic for e3_dde / e2_dde. MMP, 12/04/2026.
assert(~ismember('s1',P.vars),'lift_s1: s1 already in the registry');
[M,N] = size(P.C);  Cn = cell(M,N);
for i = 1:M
    for j = 1:N
        B = P.C{i,j};
        if isempty(B),  continue,   end
        vo = B.vars.out;    vi = B.vars.in;
        n3 = numel(intersect(vo,vi));   n2 = numel(vo) - n3;
        vo2 = [vo(1:n2), {'s1'}, vo(n2+1:end)];     vi2 = [{'s1'}, vi];
        ZL = [B.ZL(1:n2), {0}, B.ZL(n2+1:end)];     ZR = [{0}, B.ZR];
        dmo = [B.dom.out(1:n2,:); doms1; B.dom.out(n2+1:end,:)];
        dmi = [doms1; B.dom.in];
        old = B.params;
        % zero cells as sized sparse matrices: sopvar/mtimes sizes its
        % alignment from the first cell, so a [] cell there breaks it
        nr = B.dims(1)*prod(cellfun(@numel,ZL));    nc = B.dims(2)*prod(cellfun(@numel,ZR));
        if n3==0,   Pn = cell(3,1);   else,   Pn = cell([3,3*ones(1,n3)]);  end
        Pn(:) = {sparse(nr,nc)};
        for g = 1:numel(old)
            if ~isempty(old{g}),  Pn{1 + 3*(g-1)} = old{g};  end
        end
        Cn{i,j} = sopvar(Pn,struct('out',{vo2},'in',{vi2}),ZL,ZR,struct('out',dmo,'in',dmi),B.dims);
    end
end
[vars,ord] = sort([{'s1'}, P.vars]);
dom = [doms1; P.dom];   dom = dom(ord,:);
so = [true(M,1), P.space_out];  so = so(:,ord);
si = [true(N,1), P.space_in];   si = si(:,ord);
meta = struct('vars',{vars},'dom',dom,'space_out',so,'space_in',si,'dim_out',P.dim_out,'dim_in',P.dim_in);
L = opvar(Cn,meta);
end
