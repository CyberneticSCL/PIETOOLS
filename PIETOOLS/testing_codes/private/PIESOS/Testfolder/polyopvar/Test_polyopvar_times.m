function Test_polyopvar_times()
% Test_polyopvar_times.m -- one local function for each case:
%   case_constant_term      product of distributed polynomials, one of
%                           which has a constant (degree-0) term, e.g
%   case_single_nonzero     @polyopvar/times.m for B with a single nonzero
%                           in B.Z (e.g
%   case_row_blocks         A.*B for vectors with the same number of rows
%                           in different row-blocks, e.g. (M*v).*v
%
% DJ (CC), 10/15/2026: Initial coding;
% DJ (CC), 10/23/2026: Merge Test_polyopvar_times_constant_term,
%   Test_polyopvar_times_single_nonzero into this test, as cases;
% DJ (CC), 12/06/2026: Add case_row_blocks, factors in different
%   row-blocks (split by @tensopmat/otimes, an error before);

cases = {@case_constant_term, @case_single_nonzero, @case_row_blocks};
nfail = 0;
for i=1:numel(cases)
    tstart = tic;
    try
        cases{i}();
        fprintf('PASS  %s (%.1f s)\n',func2str(cases{i}),toc(tstart));
    catch err
        nfail = nfail+1;
        fprintf('FAIL  %s\n      %s\n',func2str(cases{i}),err.message);
        for k=1:min(3,numel(err.stack))
            fprintf('        in %s, line %d\n',err.stack(k).name,err.stack(k).line);
        end
    end
end
if nfail>0
    error('Test_polyopvar_times: %d of %d cases failed.',nfail,numel(cases));
end
fprintf('Test_polyopvar_times: all %d cases passed.\n',numel(cases));
end

%% --------------------------------------------------------------------------
function case_constant_term()
% case_constant_term -- product of distributed
% polynomials, one of which has a constant (degree-0) term, e.g.
% lam*(R^2-<u,u>). The constant is stored as a tensopvar without
% variables, so the product needs otimes(intop,tensopvar) and
% otimes(tensopvar,intop).
% The value of the product at polynomial states is compared with that
% computed by direct integration (ground truth independent of the product
% code).
%

    tol = 1e-9;
    pvar s
    dom = [0,1];
    ncases = 0;

    % States a, b (functions of s), functionals built from innerprod
    x = polyopvar({'a';'b'},[1;1],{'s'},dom,true(2,1));
    a_x = polyopvar({'a'},1,{'s'},dom,true);
    b_x = polyopvar({'b'},1,{'s'},dom,true);
    rng(7);
    for icase = 1:3
        a = rand_poly([1,1],s,2,5);         b = rand_poly([1,1],s,2,5);
        vals = struct('a',a,'b',b);
        R2 = 3+icase;
        c1 = 0.5*icase;
        switch icase
            case 1
                lam = innerprod(a_x,a_x);                    lam_val = int(a^2,s,0,1);
                ipg = innerprod(a_x,a_x);                    ipg_val = int(a^2,s,0,1);
            case 2
                lam = innerprod(a_x,b_x)+2*innerprod(b_x,b_x);  lam_val = int(a*b,s,0,1)+2*int(b^2,s,0,1);
                ipg = innerprod(a_x,a_x);                    ipg_val = int(a^2,s,0,1);
            case 3
                lam = c1*innerprod(b_x,b_x);                 lam_val = c1*int(b^2,s,0,1);
                ipg = innerprod(a_x,b_x);                    ipg_val = int(a*b,s,0,1);
        end
        g = R2-ipg;                                          g_val = R2-ipg_val;
        expected = double(lam_val*g_val);
        if abs(expected)<1e-6
            error("case_constant_term (case %d): value is zero, the test is vacuous.",icase)
        end
        % lam*g, g*lam, lam.*g, g.*lam
        prods = {lam*g, g*lam, lam.*g, g.*lam};
        for k=1:numel(prods)
            val = double(eval_V(prods{k},vals));
            if abs(val-expected)>tol*max(1,abs(expected))
                error("case_constant_term failed (case %d, product %d): value %g, expected %g.",icase,k,val,expected)
            end
            ncases = ncases+1;
        end
    end

    % Product of two functionals which both have constant terms: (R2-<a,a>)*(R3-<b,b>)
    a = rand_poly([1,1],s,2,5);             b = rand_poly([1,1],s,2,5);
    vals = struct('a',a,'b',b);
    g1 = 2-innerprod(a_x,a_x);              g2 = 5-innerprod(b_x,b_x);
    expected = double((2-int(a^2,s,0,1))*(5-int(b^2,s,0,1)));
    val = double(eval_V(g1*g2,vals));
    if abs(val-expected)>tol*max(1,abs(expected))
        error("case_constant_term failed (two constant terms): value %g, expected %g.",val,expected)
    end
    ncases = ncases+1;

    fprintf('case_constant_term passed (%d cases).\n',ncases)
end

%% --------------------------------------------------------------------------
function case_single_nonzero()
% case_single_nonzero -- @polyopvar/times.m for B with a
% single nonzero in B.Z (e.g. a single state x) and A with several
% monomials, e.g. (x+2*x^2).*x: the value is compared with the explicit
% product of the polynomials in the values of the states.
%

    tol = 1e-10;
    pvar s
    polyopvar x(s) y(s)
    xv = 2+3*s;     yv = 1-s^2;
    ncases = 0;

    cases = {   (x+2*(x.*x)).*x,                    (xv+2*xv^2)*xv
                x.*(x+2*(x.*x)),                    xv*(xv+2*xv^2)
                (x+(x.*x)+3*(x.*x.*x)).*x,          (xv+xv^2+3*xv^3)*xv
                (x+y).*x,                           (xv+yv)*xv
                (x+y).*y,                           (xv+yv)*yv
                (x+2*y+x.*y).*y,                    (xv+2*yv+xv*yv)*yv
                (x+y).*(x+y),                       (xv+yv)^2     };
    for k=1:size(cases,1)
        Y = apply_poly(cases{k,1},{xv,yv});
        D = Y-cases{k,2};
        if ~isempty(nonzeros(D.coefficient)) && max(abs(nonzeros(D.coefficient)))>tol
            error("case_single_nonzero failed (%d): residual %.3e.",k,max(abs(nonzeros(D.coefficient))))
        elseif isempty(nonzeros(polynomial(cases{k,2}).coefficient))
            error("case_single_nonzero (%d): reference value is zero; test would be vacuous.",k)
        end
        ncases = ncases+1;
    end

    fprintf('case_single_nonzero passed (%d cases).\n',ncases)
end

%% --------------------------------------------------------------------------
function case_row_blocks()
% case_row_blocks -- A.*B for vectors with the same number of rows in
% different row-blocks, e.g. (M*v).*v (one row-block of 2 rows, and one
% per state): @tensopmat/otimes splits both to the common refinement of
% their row-blocks. The value is compared with the elementwise product of
% the values of A and B at polynomial states, the row-blocks of A.*B with
% the common refinement.
%

    tol = 1e-10;
    pvar s1 s2
    v = polyopvar({'x1';'x2';'x3'},{'s1','s2'},[0,1;-1,2],[1 0;1 1;0 1]);
    y = polyopvar('y',2,{'s1','s2'},[0,1;-1,2]);
    vals = struct('x1',1+s1-2*s1^2,'x2',s1*s2-2+s2^2,'x3',3-s2,'y',[1+s1*s2;2-s2]);
    M2 = [2 1;0 3];     M3 = [1 2 0;-1 0 1;0 1 1];
    v12 = v(1:2);
    F1 = [1;2]*(v'*v);                  % functionals in one row-block
    F2 = [v(1)'*v(1); v(2)'*v(2)];      % and in two
    % Factors A, B, with row-blocks: [2] and [1;1], [3] and [1;1;1], [2;1]
    % and [1;2], y.*[x;x] for a 2x1 state y, degree 2
    cases = {   M2*v12,                 v12
                v12,                    M2*v12
                M3*v,                   v
                [M2*v12; v(3)],         [v(1); M2*v(2:3)]
                y,                      [v(1); v(1)]
                [y; v(3)],              M3*v
                F1,                     F2
                (M2*v12).*(M2*v12),     v12.*v12        };
    for k=1:size(cases,1)
        A = cases{k,1};     B = cases{k,2};
        if isequal(A.C.dims.out,B.C.dims.out)
            error("case_row_blocks (%d): the factors have the same row-blocks; test would be vacuous.",k)
        end
        AB = A.*B;
        rends = union(cumsum(A.C.dims.out),cumsum(B.C.dims.out));
        if ~isequal(AB.C.dims.out,diff([0;rends(:)]))
            error("case_row_blocks failed (%d): row-blocks %s, expected the common refinement %s.", ...
                k,mat2str(AB.C.dims.out'),mat2str(diff([0;rends(:)])'))
        end
        ref = polynomial(eval_by_name(A,vals).*eval_by_name(B,vals));
        D = polynomial(eval_by_name(AB,vals))-ref;
        if isempty(nonzeros(ref.coefficient))
            error("case_row_blocks (%d): reference value is zero; test would be vacuous.",k)
        elseif ~isempty(nonzeros(D.coefficient)) && max(abs(nonzeros(D.coefficient)))>tol
            error("case_row_blocks failed (%d): residual %.3e.",k,max(abs(nonzeros(D.coefficient))))
        end
    end
    % Different numbers of rows: still an error
    err_caught = false;
    try
        v12.*v; %#ok<VUNUS>
    catch
        err_caught = true;
    end
    if ~err_caught
        error("case_row_blocks failed: v(1:2).*v (2 and 3 rows) was not rejected.")
    end

    fprintf('case_row_blocks passed (%d cases).\n',size(cases,1)+1)
end

%% ---- helpers --------------------------------------------------------------

function Y = eval_by_name(P,vals)
% Evaluate the polyopvar P at the states vals.(name) (apply_poly).
xv = cellfun(@(n) vals.(n),P.varname(:)','UniformOutput',false);
Y = apply_poly(P,xv);
end

function Y = eval_V(V,vals)
% Evaluate the functional V (polyopvar of intop kernels, or constant tensopvar) at the
% states vals.(name), polynomials in s. The dummy variables of s are numbered over the
% factors of the monomial, and named s_j if the monomial has more than 1 factor.
Y = 0;
Zf = full(V.Z);
for k=1:size(Zf,1)
    op = V.C.ops{1,k};
    if isempty(op), continue, end
    idcs = Zf(k,Zf(k,:)~=0);
    d = numel(idcs);
    if d==0
        % Constant term: tensopvar with a sopvar without variables
        Y = Y + op.ops{1}.params{1};
        continue
    end
    v = 1;
    for j=1:d
        xj = vals.(V.varname{idcs(j)});
        if d>1
            xj.varname(strcmp(xj.varname,'s')) = {['s_',num2str(j)]};
        end
        v = kron(v,xj);
    end
    Y = Y + apply_op(op,v);
end
end
