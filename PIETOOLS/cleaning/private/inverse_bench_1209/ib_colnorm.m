function n = ib_colnorm(E)
% N = IB_COLNORM(E) the Hilbert-Schmidt norm of the 'opvar' E with one
% block column whose input is R^q: sqrt of the sum over the block rows of
% the squared L2 norms of the q columns (on an R^p row, the Frobenius norm
% of the matrix). NaN when the input has spatial variables.
% The functions E e_j are evaluated in double at a tensor Gauss-Legendre
% grid exact for their squares (at most 80 nodes per variable), so no
% polynomial product of possibly huge coefficients is formed.
%
% DB, 12/09/2026: Initial coding.
n2 = 0;
for i = 1:size(E.C,1)
    blk = E.C{i,1};
    if isempty(blk),    continue,   end
    if ~isempty(blk.vars.in),   n = NaN;    return,     end
    q = blk.dims(2);
    if isempty(blk.vars.out)
        M = full(blk.params{1});    n2 = n2 + sum(M(:).^2);     continue
    end
    F = apply_sopvar(blk,polynomial(eye(q)));
    vo = blk.vars.out;  dom = blk.dom.out;  nv = numel(vo);
    if ~isa(F,'polynomial'),    F = polynomial(F);  end
    dm = F.degmat;  cf = F.coefficient;     vn = F.varname;
    % Gauss-Legendre grid per variable
    xs = cell(1,nv);    ws = cell(1,nv);
    for k = 1:nv
        col = find(strcmp(vn,vo{k}),1);
        dk = 0;     if ~isempty(col) && ~isempty(dm),  dk = full(max(dm(:,col)));  end
        nq = min(dk+2,80);
        kk = 1:nq-1;    bb = kk./sqrt(4*kk.^2-1);
        [V,D] = eig(diag(bb,1)+diag(bb,-1));
        [x,io] = sort(diag(D));     w = 2*V(1,io)'.^2;
        a = dom(k,1);   b = dom(k,2);
        xs{k} = a+(b-a)*(x+1)/2;    ws{k} = w*(b-a)/2;
    end
    G = cell(1,nv);     W = cell(1,nv);
    [G{:}] = ndgrid(xs{:});     [W{:}] = ndgrid(ws{:});
    np = numel(G{1});   wq = ones(np,1);    Mon = ones(np,size(dm,1));
    for k = 1:nv
        wq = wq.*W{k}(:);
        col = find(strcmp(vn,vo{k}),1);
        if ~isempty(col),   Mon = Mon.*(G{k}(:).^(full(dm(:,col)).'));   end
    end
    % any variable of F that is not an output variable is an error
    if any(~ismember(vn,vo)),   error('ib_colnorm:var','Unexpected variable in E.');  end
    vals = Mon*full(cf);                    % np x (p*q)
    n2 = n2 + sum(wq.*sum(vals.^2,2));
end
n = sqrt(max(n2,0));
end
