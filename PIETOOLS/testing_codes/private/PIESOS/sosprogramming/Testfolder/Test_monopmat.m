function Test_monopmat()
% TEST_MONOPMAT tests monopmat, the basis of tensor-PI operators acting on
% the entries of a basis Z of distributed monomials, with the factors of
% each block read from Z, using assertions.
%
% Oracles:
%  - Part A: for bases whose factors all depend on all variables of their
%    entry (the bases the earlier monopmat represented by numbers of
%    copies), the result must be identical (isequal) to that of
%    monopmat_old, the copy of the earlier monopmat, but in pointwise
%    blocks of factors of the same state: there the rows applied to a
%    generic input must be the distinct rows of monopmat_old, each times
%    sqrt(number of copies), matched bijectively by their values at
%    points (check_blocks);
%  - Parts B-C: for monomials of factors on different variables, e.g.
%    x1(s1) o x2(s1,s2), and with ODE factors, the rows of Zop applied
%    (apply_op) to a separable polynomial input are matched bijectively
%    against the multiplier and integral terms of each factor, computed
%    by hand in closed form, and multiplied over the factors, with the
%    copies of the output variables numbered over the factors (otype 2);
%  - Part D: the output space (opts.out), degs.out; Part E: errors.

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - Test_monopmat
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
% DJ (CC), 11/25/2026: Initial coding, as Test_monopmat_basis;
% DJ (CC), 11/25/2026: Renamed Test_monopmat (monopmat_basis renamed
%                        monopmat; the old test is Test_monopmat_old);
%                        Part F (depmat2basis);
% DJ (CC), 11/28/2026: Cases that compare with monopmat_old skipped if it
%                        is not on the path (PIETOOLS);
% DJ (CC), 11/28/2026: depmat2basis takes the basis as a struct: Part F
%                        gives monopmat the struct of the space
%                        (space2struct), with opts.out;
% DJ (CC), 11/28/2026: case_B7: rows of a pointwise output with output
%                        monomials on a variable of a later factor (they
%                        were misplaced in the rows of that factor);
% DJ (CC), 11/28/2026: PIETOOLS: monopmat takes only a 'polyopvar' basis:
%                        Part F (the struct form, depmat2basis) deleted;
% DJ (CC), 12/07/2026: Pointwise rows of factors of the same state are kept
%                        once, scaled by sqrt(number of copies): Part A
%                        compares such blocks with monopmat_old by their
%                        distinct rows (check_blocks), case_B6 row counts,
%                        new case_B8; new case_B9, pointwise blocks whose
%                        factors have no rows (exclude with sep): 0 rows;

% NOTES
% - Needs apply_sopvar (sopvar/misc of PIETOOLS) on the path, and
%   monopmat_old, a copy of the earlier monopmat kept in the development
%   copy of PIESOS only: without it, Part A and the comparisons of C1, C2
%   are skipped. monopmat_old keeps the pointwise products of factors of
%   the same state in every order, so A1, A3, A7 differ from it in those
%   block rows (in A2 these factors have one row each, or only multiplier
%   rows: no copies).
% - Domains avoid 0 as an endpoint, so that an integral term cannot
%   coincide with a multiplier term by accident; states have size 1 in the
%   hand-computed cases.

cases = {
    'A1: x(s), [x;xox;xoxox], degs 0 and 2, otype 1 and 2',            @case_A1
    'A2: x(s), otype 3, exclude upper, sep',                            @case_A2
    'A3: x(s1,s2), degs per block and factor, otype 3, exclude, sep',   @case_A3
    'A4: y(s) in R^2, otype 2',                                         @case_A4
    'A5: [x1;x2;x1ox1], output-only s2, exclude per block',             @case_A5
    'A6: opts.out with an output-only variable s3, degs.out',           @case_A6
    'A7: opts.out without s2 (integrated out)',                         @case_A7
    'A8: [xo;x1], ODE state mapped to s1',                              @case_A8
    'B1: x1(s1)ox2(s1,s2), both orders: factors, copies, rows',         @case_B1
    'B2: x1ox2, degs.in 1 split per variable, hand rows (otype 1, 2)',  @case_B2
    'B3: x1ox2, exclude (3x3, 3x1, cell) per factor, hand rows',        @case_B3
    'B4: x1ox2, sep along s1, hand rows',                               @case_B4
    'B5: x2ox1, hand rows; composition with 2*Z',                       @case_B5
    'B6: x1ox2ox2, three factors: factors, copies, otype 3',            @case_B6
    'B7: pointwise, degs.out on later factors: products of factor rows', @case_B7    % DJ (CC), 11/28/2026
    'B8: pointwise, factors of the same state: distinct products once', @case_B8     % DJ (CC), 12/07/2026
    'B9: pointwise, factors without rows (exclude, sep): 0 rows',       @case_B9     % DJ (CC), 12/07/2026
    'C1: x1oxo (ODE factor): identity factor, rows as monopmat_old',        @case_C1
    'C2: x1(s1)ox3(s2): two factors, rows as the 2D factor',            @case_C2
    'D1: opts.out with s3: output variables and degs.out per factor',   @case_D1
    'D2: x1oxo with opts.out: no copy of s3 for the ODE factor',        @case_D2
    'E1: errors and warnings',                                          @case_E1
    };
% Cases whose oracle is monopmat_old: skipped without it                    % DJ (CC), 11/28/2026: start
needs_old = {'A1','A2','A3','A4','A5','A6','A7','A8'};
has_old = exist('monopmat_old','file')==2;
nfail = 0;      nskip = 0;
for i=1:size(cases,1)
    if ~has_old && ismember(cases{i,1}(1:2),needs_old)
        fprintf('%-68s SKIP (no monopmat_old)\n',cases{i,1});
        nskip = nskip+1;
        continue
    end
    if ~run_case(cases{i,1},cases{i,2})
        nfail = nfail+1;
    end
end
nrun = size(cases,1)-nskip;
fprintf('\n================ Test_monopmat: %d / %d cases passed, %d skipped ================\n',nrun-nfail,nrun,nskip);
if nfail>0
    error('Test_monopmat: %d / %d cases FAILED.',nfail,nrun);
end                                                                         % DJ (CC), 11/28/2026: end

end


%% ========================================================================
function ok = run_case(name,fn)
% Run one test case, reporting PASS/FAIL without halting the whole suite.
try
    fn();
    ok = true;
    fprintf('%-68s PASS\n',name);
catch ME
    ok = false;
    fprintf('%-68s FAIL: %s\n',name,ME.message);
end
end

function S = states()
% States on s1 in [0.3,1.7], s2 in [-1.6,-0.4] (s3 in [2,3] only as an
% output variable)
S.dom = [0.3,1.7; -1.6,-0.4; 2,3];
S.x  = polyopvar('x',polynomial({'s1'}),S.dom(1,:));
S.x1 = polyopvar('x1',polynomial({'s1'}),S.dom(1,:));
S.x2 = polyopvar('x2',polynomial({'s1','s2'}),S.dom(1:2,:));
S.x3 = polyopvar('x3',polynomial({'s2'}),S.dom(2,:));
S.y  = polyopvar('y',2,polynomial({'s1'}),S.dom(1,:));
S.xo = polyopvar({'xo'},1,{'s1'},S.dom(1,:),false);
end


%% ======================== Part A: as monopmat_old =======================
function Zm = monopmat_ref(Z,degs,opts)
% monopmat_old for a basis Z whose factors all depend on all variables of
% their entry: copies Z.C.depmat.out, every block mapping to all output
% variables (those of Z used, or opts.out)
C = Z.C;
q = size(C.ops,1);
vars_in = reshape(C.vars.out,1,[]);     dom_in = C.dom.out;
dims = zeros(q,1);
for i=1:q
    blk = C.ops{i,find(~cellfun(@isempty,C.ops(i,:)),1)};
    dims(i) = blk.dims(1,1);
end
depin = full(double(C.depmat.out));
if isfield(opts,'out')
    vars_out = opts.out.vars;   dom_out = opts.out.dom;
    opts = rmfield(opts,'out');
else
    is_used = any(depin,1);
    vars_out = vars_in(is_used);    dom_out = dom_in(is_used,:);
end
Zm = monopmat_old(dims,struct('in',{vars_in},'out',{vars_out}),struct('in',dom_in,'out',dom_out), ...
    struct('in',depin,'out',true(q,numel(vars_out))),degs,opts);
end

function check_as_monopmat(Z,degs,opts)
Zb = monopmat(Z,degs,opts);
Zm = monopmat_ref(Z,degs,opts);
%assert(isequal(size(Zb),size(Zm)),'size %s differs from monopmat_old %s',mat2str(size(Zb)),mat2str(size(Zm))); % DJ (CC), 12/07/2026 (was)
%assert(isequal(Zb,Zm),'monopmat differs from monopmat_old');
check_blocks(Zb,Zm,'monopmat');                                             % DJ (CC), 12/07/2026
end

function check_blocks(Zb,Zm,label)                                          % DJ (CC), 12/07/2026: start
% Zb (monopmat) against Zm (monopmat_old): the same spaces, and each block
% identical (isequal), but pointwise blocks of several factors, in which
% Zb keeps each product of rows of factors of the same state once: there
% the factors must act on the same spaces, and the rows applied to a
% generic input (the same for factors of the same space) must be the
% distinct rows of Zm applied to it, each times sqrt(number of copies)
assert(isequal(size(Zb.ops),size(Zm.ops)),'%s: %d x %d blocks, monopmat_old %d x %d',label,size(Zb.ops),size(Zm.ops));
assert(isequal(Zb.dims.in,Zm.dims.in) && isequal(Zb.vars,Zm.vars) && isequal(Zb.dom,Zm.dom) ...
    && isequal(Zb.depmat,Zm.depmat),'%s: spaces differ from monopmat_old',label);
is_reduced = false(size(Zb.ops,1),1);
for i=1:size(Zb.ops,1)
    for j=1:size(Zb.ops,2)
        Bb = Zb.ops{i,j};   Bm = Zm.ops{i,j};
        if isequal(Bb,Bm)
            continue
        end
        nf = size(Bm.ops,2);
        assert(isa(Bm,'tensopvar') && nf>1 && Bm.otype(1)==1 && isequal(Bb.otype,Bm.otype) ...
            && size(Bb.ops,2)==nf,'%s: block (%d,%d) differs from monopmat_old',label,i,j);
        X = cell(1,nf);
        for k=1:nf
            Fb = Bb.ops{1,k};   Fm = Bm.ops{1,k};
            assert(isequal({Fb.vars,Fb.dom,Fb.ZL,Fb.ZR,Fb.dims(2)},{Fm.vars,Fm.dom,Fm.ZL,Fm.ZR,Fm.dims(2)}), ...
                '%s: block (%d,%d), factor %d acts on other spaces than in monopmat_old',label,i,j,k);
            X{k} = generic_input(Fm.vars.in,Fm.dims(2));
        end
        match_distinct(apply_block(Bb,X),apply_block(Bm,X),sprintf('%s, block (%d,%d)',label,i,j));
        is_reduced(i) = true;
    end
end
assert(isequal(Zb.dims.out(~is_reduced),Zm.dims.out(~is_reduced)),'%s: rows of the blocks differ from monopmat_old',label);
end

function p = generic_input(vars_in,n)
% A polynomial of n components in the variables VARS_IN, not separable and
% without special coefficients, so that distinct rows of an operator give
% distinct responses (a separable input can make them coincide)
p = polynomial(zeros(n,1));
for c=1:n
    pc = polynomial(1+0.13*c);
    cross = polynomial(1);
    for v=1:numel(vars_in)
        sv = polynomial(vars_in(v));
        pc = pc + (0.37+0.11*v-0.05*c)*sv - (1.3-0.17*v)*sv^3;
        cross = cross*sv;
    end
    if numel(vars_in)>1
        pc = pc + (0.8+0.07*c)*cross^2;
    end
    p(c) = pc;
end
end

function match_distinct(Yb,Ym,label)
% The rows of Yb must be the distinct rows of Ym, each times the square
% root of its number of copies, with at least one copy: matched
% bijectively by their values at 6 points
names = unique([Yb.varname(:);Ym.varname(:)]);
pts = 0.3 + mod((1:6)'*(sqrt(2)+(0:numel(names)-1)*sqrt(3)),1);
Vb = eval_rows(Yb,names,pts);     Vm = eval_rows(Ym,names,pts);
tol = 1e-9*max(1,max(abs(Vm(:))));
[~,ia,ic] = uniquetol(Vm,tol,'ByRows',true,'DataScale',1);
ncopies = accumarray(ic,1);
assert(any(ncopies>1),'%s: differs from monopmat_old, but has no copies of a row',label);
Vexp = sqrt(ncopies).*Vm(ia,:);
assert(size(Vb,1)==size(Vexp,1),'%s: %d rows, expected the %d distinct of the %d of monopmat_old',label,size(Vb,1),size(Vexp,1),size(Vm,1));
[is_found,loc] = ismembertol(Vb,Vexp,tol,'ByRows',true,'DataScale',1);
assert(all(is_found) && numel(unique(loc))==numel(loc),'%s: rows are not the distinct rows of monopmat_old times sqrt(copies)',label);
end

function V = eval_rows(Y,names,pts)
% Values of the rows of the polynomial column Y (rows) at the points PTS
% (columns; PTS has a row per point, a column per variable in NAMES)
[~,loc] = ismember(Y.varname,names);
degmat = full(Y.degmat);
V = zeros(size(Y,1),size(pts,1));
for p=1:size(pts,1)
    V(:,p) = full(Y.coefficient.'*prod(pts(p,loc).^degmat,2));
end
end                                                                         % DJ (CC), 12/07/2026: end

function case_A1()
S = states();
Z = dmonomials(S.x,(1:3)');
check_as_monopmat(Z,0,struct());
check_as_monopmat(Z,2,struct('otype',2));
end

function case_A2()
S = states();
Z = dmonomials(S.x,(1:3)');
check_as_monopmat(Z,struct('in',3,'out',1),struct('otype',3,'exclude',[false;false;true],'sep',true));
end

function case_A3()
S = states();
Z = dmonomials(S.x2,[1;2]);
E = false(3,3);     E(3,2) = true;
check_as_monopmat(Z,struct('in',{{1,[1 1;0 1]}},'out',0),struct('otype',3,'exclude',E,'sep',[true false]));
end

function case_A4()
S = states();
Z = dmonomials(S.y,[1;2]);
check_as_monopmat(Z,1,struct('otype',2));
end

function case_A5()
S = states();
Z = [S.x1; S.x2; otimes(S.x1,S.x1)];
check_as_monopmat(Z,struct('in',1,'out',1),struct('otype',2, ...
    'exclude',{{[false;false;true],false(3,3),[true;false;false]}}));
end

function case_A6()
S = states();
Z = dmonomials(S.x,[1;2]);
out = struct('vars',{{'s1','s3'}},'dom',S.dom([1,3],:));
check_as_monopmat(Z,struct('in',1,'out',[1 2]),struct('otype',2,'out',out));
end

function case_A7()
S = states();
Z = dmonomials(S.x2,[1;2]);
out = struct('vars',{{'s1'}},'dom',S.dom(1,:));
check_as_monopmat(Z,1,struct('otype',1,'out',out));
end

function case_A8()
S = states();
check_as_monopmat([S.xo; S.x1],1,struct('otype',2));
end


%% ======================== Part B: mixed factors =========================
function [Z12,Z21] = mixed_bases(S)
% x1(s1) o x2(s1,s2) and x2(s1,s2) o x1(s1)
Zf = dmonomials([S.x1;S.x2],[1 1],'full');
Z12 = Zf{1,:};      Z21 = Zf{2,:};
assert(isequal(coef_dep(Z12),[true false;true true]) && isequal(coef_dep(Z21),[true true;true false]), ...
    'Test setup: the rows of dmonomials(...,''full'') are not x1ox2 and x2ox1.');
end

function dep = coef_dep(Z)
% Variables of each factor of the first coefficient of the first row of Z.C
blk = Z.C.ops{1,find(~cellfun(@isempty,Z.C.ops(1,:)),1)};
dep = logical(full(blk.depmat.out));
end

function rows = factor_rows(outvars,dom,expo,degR,keep,is_sep)
% Hand responses of one factor (state size 1) to the separable input
% prod_v t_v^expo(v): for each kept combination of term types along its
% variables (multiplier, lower, upper integral; first variable fastest),
% the products over the variables of
%   multiplier: s^e (no kernel monomial),
%   lower:      int_a^s t^(r+e) dt,     r in degR{v},
%   upper:      int_s^b t^(r+e) dt,
% or, along a separable variable, int_a^b t^(r+e) dt for lower and upper.
% OUTVARS are the names the output variables have in the output of Zop.
nv = numel(outvars);
if nargin<5 || isempty(keep)
    keep = true([3*ones(1,nv),1,1]);
end
if nargin<6
    is_sep = false(1,nv);
end
resp = cell(3,nv);
for v=1:nv
    s = polynomial(outvars(v));
    a = dom(v,1);   b = dom(v,2);   e = expo(v);
    pows = reshape(degR{v},1,[])+e+1;
    resp{1,v} = {s^e};
    if is_sep(v)
        resp{2,v} = arrayfun(@(p) polynomial((b^p-a^p)/p),pows,'UniformOutput',false);
        resp{3,v} = {};
    else
        resp{2,v} = arrayfun(@(p) (s^p-a^p)/p,pows,'UniformOutput',false);
        resp{3,v} = arrayfun(@(p) (b^p-s^p)/p,pows,'UniformOutput',false);
    end
end
if nv==0
    rows = {polynomial(1)};
    return
end
rows = {};
types = cell(1,nv);
for c=reshape(find(keep(:)),1,[])
    [types{:}] = ind2sub([3*ones(1,nv),1],c);
    rows_c = {polynomial(1)};
    for v=1:nv
        rows_c = products(rows_c,resp{types{v},v});
    end
    rows = [rows,rows_c];                                                   %#ok<AGROW>
end
end

function rows = products(A,B)
% All products of an element of A with an element of B
rows = cell(1,numel(A)*numel(B));
for i=1:numel(A)
    for j=1:numel(B)
        rows{(i-1)*numel(B)+j} = A{i}*B{j};
    end
end
end

function rows = block_rows(fctr_rows)
% Rows of a tensor product of factors: all products of a row of each
rows = {polynomial(1)};
for k=1:numel(fctr_rows)
    rows = products(rows,fctr_rows{k});
end
end

function Y = apply_block(blk,X)
% Response of a block (tensopvar) to the factors X, with the empty
% parameters of the excluded terms filled for apply_sopvar
for k=1:size(blk.ops,2)
    blk.ops{1,k} = fill_empty_params(blk.ops{1,k});
end
Y = cleanpoly(apply_op(blk,X),1e-12);
end

function match_rows(Y,expected,label)
% Bijective match of the rows of Y with the expected responses
nr = size(Y,1);
assert(nr==numel(expected),'%s: %d rows, expected %d',label,nr,numel(expected));
is_used = false(nr,1);
for c=1:numel(expected)
    is_found = false;
    for r=reshape(find(~is_used),1,[])
        d = cleanpoly(Y(r)-expected{c},1e-10);
        if nnz(full(d.coefficient))==0
            is_used(r) = true;      is_found = true;
            break
        end
    end
    assert(is_found,'%s: expected row %d matches no row (variables of Zop*X: %s)',label,c,strjoin(Y.varname,','));
end
end

function Pop2 = fill_empty_params(Pop)
% Excluded terms have parameters [], which apply_sopvar cannot multiply:
% replace them by zeros of the right size
params = Pop.params;
nL = prod(cellfun(@numel,Pop.ZL));
nR = prod(cellfun(@numel,Pop.ZR));
for k=1:numel(params)
    if isempty(params{k})
        params{k} = sparse(Pop.dims(1)*nL,Pop.dims(2)*nR);
    end
end
Pop2 = sopvar(params,Pop.vars,Pop.ZL,Pop.ZR,Pop.dom,Pop.dims);
end

function X = mixed_inputs(order)
% Separable inputs x1 = s1, x2 = s1*s2^2, in the order of the factors
s = polynomial({'s1','s2'});
p1 = s(1);      p2 = s(1)*s(2)^2;
if order==12
    X = {p1,p2};
else
    X = {p2,p1};
end
end

function case_B1()
% Factor k depends on the variables of factor k of the monomial; otype 2
% has a copy of s1 per factor and one of s2; 3*9 = 27 rows at degree 0
S = states();
[Z12,Z21] = mixed_bases(S);
for Zc = {Z12,Z21}
    Z = Zc{1};
    depC = coef_dep(Z);
    for ot = [1,2]
        Zop = monopmat(Z,0,struct('otype',ot));
        blk = Zop.ops{1,1};
        assert(isequal(logical(full(blk.depmat.in)),depC),'otype %d: factors on %s, expected %s',ot,mat2str(full(blk.depmat.in)),mat2str(depC));
        assert(isequal(size(blk),[27,1]),'otype %d: size %s, expected [27,1]',ot,mat2str(size(blk)));
        copies = [1,1];
        if ot==2
            copies = sum(depC,1);
        end
        assert(isequal(full(Zop.depmat.out),copies),'otype %d: copies %s, expected %s',ot,mat2str(full(Zop.depmat.out)),mat2str(copies));
        % Composes with the coefficients, factor by factor
        P = Zop*Z.C;
        assert(isequal(size(P),[27,1]),'otype %d: Zop*Z.C has size %s',ot,mat2str(size(P)));
    end
    % otype 3: a pointwise and a tensor-product block row on the entry
    Zop = monopmat(Z,0,struct('otype',3));
    assert(isequal(size(Zop.ops),[2,1]) && ~any(cellfun(@isempty,Zop.ops(:))),'otype 3: expected two block rows');
    assert(isequal(Zop.ops{1,1}.otype,[1,2]) && isequal(Zop.ops{2,1}.otype,[2,2]),'otype 3: types of the block rows');
    assert(isequal(full(Zop.depmat.out),[1,1;sum(depC,1)]),'otype 3: copies %s',mat2str(full(Zop.depmat.out)));
end
end

function case_B2()
% Total degree 1: s1 over the two factors as [1;0], s2 only in factor 2
S = states();
Z12 = mixed_bases(S);
f1 = @(nm) factor_rows(nm(1),S.dom(1,:),1,{[0;1]});
f2 = @(nm) factor_rows(nm(2:3),S.dom(1:2,:),[1,2],{0,[0;1]});
for ot = [1,2]
    if ot==1
        names = {'s1','s1','s2'};       % pointwise: one copy of each
    else
        names = {'s1_1','s1_2','s2_1'};
    end
    Zop = monopmat(Z12,struct('in',1,'out',0),struct('otype',ot));
    Y = apply_block(Zop.ops{1,1},mixed_inputs(12));
    match_rows(Y,block_rows({f1(names),f2(names)}),sprintf('otype %d',ot));
end
end

function case_B3()
% A factor keeps a term kept by the block for some type along the 3-PI
% variables it lacks
S = states();
Z12 = mixed_bases(S);
X = mixed_inputs(12);
E = false(3,3);     E(:,3) = true;          % no upper integral along s2
expected = block_rows({factor_rows({'s1_1'},S.dom(1,:),1,{0},any(~E,2)), ...
    factor_rows({'s1_2','s2_1'},S.dom(1:2,:),[1,2],{0,0},~E)});
assert(numel(expected)==18,'Test setup: 3*6 rows expected');
for excl = {E,{E}}
    Zop = monopmat(Z12,0,struct('otype',2,'exclude',excl));
    match_rows(apply_block(Zop.ops{1,1},X),expected,'exclude 3x3');
end
% 3 x 1: no multiplier along any variable of a factor
e = [true;false;false];
keep2 = ~(e|e');
expected = block_rows({factor_rows({'s1_1'},S.dom(1,:),1,{0},~e), ...
    factor_rows({'s1_2','s2_1'},S.dom(1:2,:),[1,2],{0,0},keep2)});
Zop = monopmat(Z12,0,struct('otype',2,'exclude',e));
match_rows(apply_block(Zop.ops{1,1},X),expected,'exclude 3x1');
end

function case_B4()
% Separable along s1: lower and upper integral share their parameters
S = states();
Z12 = mixed_bases(S);
expected = block_rows({factor_rows({'s1_1'},S.dom(1,:),1,{0},[],true), ...
    factor_rows({'s1_2','s2_1'},S.dom(1:2,:),[1,2],{0,0},[],[true,false])});
Zop = monopmat(Z12,0,struct('otype',2,'sep',[true,false]));
match_rows(apply_block(Zop.ops{1,1},mixed_inputs(12)),expected,'sep');
end

function case_B5()
% x2 o x1: factor 1 on (s1,s2) with copies s1_1, s2_1, factor 2 on s1_2.
% Composed with the coefficients 2*I (not skipped as an identity), the
% responses double
S = states();
[~,Z21] = mixed_bases(S);
X = mixed_inputs(21);
expected = block_rows({factor_rows({'s1_1','s2_1'},S.dom(1:2,:),[1,2],{0,0}), ...
    factor_rows({'s1_2'},S.dom(1,:),1,{0})});
Zop = monopmat(Z21,0,struct('otype',2));
match_rows(apply_block(Zop.ops{1,1},X),expected,'x2ox1');
Z2 = 2*Z21;
P = Zop*Z2.C;
match_rows(apply_block(P.ops{1,1},X),cellfun(@(p) 2*p,expected,'UniformOutput',false),'Zop*(2*Z).C');
end

function case_B6()
% Three factors, x1(s1) o x2(s1,s2) o x2(s1,s2): 3*9*9 rows at degree 0
% for otype 2, 3*45 pointwise (each product of rows of x2 o x2 once),
% copies [3,2] for otype 2
S = states();
Z = dmonomials([S.x1;S.x2],[1 2]);
depC = coef_dep(Z);
assert(isequal(depC,[true false;true true;true true]),'Test setup: x1ox2ox2 expected');
Zop = monopmat(Z,0,struct('otype',3));
assert(isequal(size(Zop.ops),[2,1]),'otype 3: expected two block rows');
nr = [135;243];                                                             % DJ (CC), 12/07/2026
for r=1:2
    blk = Zop.ops{r,1};
    assert(isequal(logical(full(blk.depmat.in)),depC),'block row %d: factors on %s',r,mat2str(full(blk.depmat.in)));
%   assert(isequal(size(blk),[243,1]),'block row %d: size %s',r,mat2str(size(blk))); % DJ (CC), 12/07/2026 (was)
    assert(isequal(size(blk),[nr(r),1]),'block row %d: size %s',r,mat2str(size(blk))); % DJ (CC), 12/07/2026
end
assert(isequal(full(Zop.depmat.out),[1,1;3,2]),'copies %s',mat2str(full(Zop.depmat.out)));
P = Zop*Z.C;
%assert(isequal(size(P),[486,1]),'Zop*Z.C has size %s',mat2str(size(P)));  % DJ (CC), 12/07/2026 (was)
assert(isequal(size(P),[378,1]),'Zop*Z.C has size %s',mat2str(size(P)));   % DJ (CC), 12/07/2026
end


function case_B7()
% Pointwise output (otype 1) with output monomials (degs.out 1) on s2,
% which a later factor maps to first (x2 in x1 o x2, x3 in x1 o x3): row
% (r1,r2) of the pointwise block applied to X1, X2 must equal the product
% of row r1 of factor 1 and row r2 of factor 2 of the tensor-product block,
% each applied to its own input (DJ (CC), 11/28/2026: the rows of the
% later factor were misplaced, by an offset without the number of its
% output monomials)
S = states();
s = polynomial({'s1','s2'});
X = {1+s(1)^2, 0.5+s(1)*s(2)-s(2)^2, 2-s(2)};
cs = {{otimes(S.x1,S.x2),X([1 2])}, {otimes(S.x1,S.x3),X([1 3])}};
dg = struct('in',1,'out',1);
for c=1:numel(cs)
    [Z,Xc] = cs{c}{:};
    Zp = monopmat(Z,dg,struct('otype',1));
    Zt = monopmat(Z,dg,struct('otype',2));
    Y = apply_block(Zp.ops{1,1},Xc);
    Yk = cell(1,2);
    for k=1:2
        Yk{k} = apply_sopvar(fill_empty_params(Zt.ops{1,1}.ops{1,k}),Xc{k});
        % the tensor-product block maps to copies of the variables: back
        % to s1, s2 for the pointwise product
        vn = Yk{k}.varname;
        for v=1:numel(vn)
            Yk{k} = subs(Yk{k},polynomial(vn(v)),polynomial({regexprep(vn{v},'_\d+$','')}));
        end
    end
    E = kron(Yk{1},Yk{2});
    pts = [0.7 -0.9; 1.4 -0.5; 0.4 -1.2];
    for p=1:size(pts,1)
        err = max(abs(double(subs(Y,s,pts(p,:)'))-double(subs(E,s,pts(p,:)'))));
        assert(err<1e-9,'case %d: a pointwise row differs from the product of the factor rows by %g',c,err);
    end
end
end


function case_B8()                                                          % DJ (CC), 12/07/2026: start
% Pointwise products commute: for factors of the same state, the rows of
% the pointwise block are the distinct products of the hand-computed rows
% of the factors, each once, times sqrt of the number of products equal to
% it (matched bijectively): x o x o x (10 of 27),
% x o x with degree 1 split as [1;0] (12 of 15: the rows both factors have
% once), x1 o x2 o x2 (3*45 of 3*81). Not for factors with different
% coefficients (x o T*x, T an integral), nor for tensor-product rows. The
% input of x2 is not separable (the sum of the responses to two monomials),
% else distinct products of rows of x2 o x2 coincide on it
S = states();
s = polynomial({'s1','s2'});
f0 = factor_rows({'s1'},S.dom(1,:),1,{0});
f1 = factor_rows({'s1'},S.dom(1,:),1,{[0;1]});
f2 = cellfun(@plus,factor_rows({'s1','s2'},S.dom(1:2,:),[2,2],{0,0}), ...
    factor_rows({'s1','s2'},S.dom(1:2,:),[1,3],{0,0}),'UniformOutput',false);
p2 = s(1)^2*s(2)^2 + s(1)*s(2)^3;
cs = {
    dmonomials(S.x,3),          0,                      {s(1),s(1),s(1)},   {f0,f0,f0},     10
    dmonomials(S.x,2),          struct('in',1,'out',0), {s(1),s(1)},        {f1,f0},        12
    dmonomials([S.x1;S.x2],[1 2]), 0,                   {s(1),p2,p2},       {f0,f2,f2},     135
    };
for c=1:size(cs,1)
    [Z,dg,X,F,nexp] = cs{c,:};
    [expected,ncopies] = distinct_rows(block_rows(F));
    expected = cellfun(@(p,m) sqrt(m)*p,expected,num2cell(ncopies),'UniformOutput',false);
    assert(numel(expected)==nexp,'Test setup %d: %d distinct products, expected %d',c,numel(expected),nexp);
    Zop = monopmat(Z,dg,struct('otype',1));
    match_rows(apply_block(Zop.ops{1,1},X),expected,sprintf('case %d',c));
    % The tensor-product rows of otype 3 keep every order
    Zop = monopmat(Z,dg,struct('otype',3));
    assert(isequal(Zop.dims.out(:),[nexp;numel(block_rows(F))]),'case %d, otype 3: rows %s',c,mat2str(Zop.dims.out));
end
% Different coefficients of the factors: all 3*3 products
T = sopvar({0;1;0},struct('in',{{'s1'}},'out',{{'s1'}}),{0},{0},struct('in',S.dom(1,:),'out',S.dom(1,:)),[1,1]);
Zop = monopmat(otimes(S.x,T*S.x,2),0,struct('otype',1));
assert(Zop.dims.out==9,'x o T*x: %d rows, expected 9',Zop.dims.out);
end

function [D,ncopies] = distinct_rows(rows)
% The distinct polynomials D in the cell ROWS, in order of first
% appearance, and the number ncopies(c) of rows equal to D{c}
D = {};     ncopies = [];
for r=1:numel(rows)
    is_new = true;
    for c=1:numel(D)
        d = cleanpoly(rows{r}-D{c},1e-10);
        if nnz(full(d.coefficient))==0
            is_new = false;
            ncopies(c) = ncopies(c)+1;                                      %#ok<AGROW>
            break
        end
    end
    if is_new
        D{end+1} = rows{r};                                                 %#ok<AGROW>
        ncopies(end+1) = 1;                                                 %#ok<AGROW>
    end
end
end                                                                         % DJ (CC), 12/07/2026: end

function case_B9()                                                          % DJ (CC), 12/07/2026: start
% With sep, excluding one integral excludes both, so exclude [1;0;1] or
% [1;1;0] with sep leaves a factor no term: the pointwise block must have 0
% rows (the reduction of 12/06 errored there for factors of the same
% state), for otype 1 and 3, two and three factors of one state, and a
% monomial of two states; per block, next to a block with rows
S = states();
dg = struct('in',1,'out',0);
Zs = {dmonomials(S.x,2), dmonomials(S.x,3), otimes(S.x1,S.x2)};
for c=1:numel(Zs)
    for e = {[true;false;true],[true;true;false]}
        for ot = [1,3]
            Zop = monopmat(Zs{c},dg,struct('otype',ot,'exclude',e{1},'sep',true));
            assert(all(Zop.dims.out==0),'basis %d, exclude %s, otype %d: rows %s, expected none', ...
                c,mat2str(e{1}),ot,mat2str(Zop.dims.out(:)'));
        end
    end
end
Z = dmonomials(S.x,(1:2)');
Zop = monopmat(Z,dg,struct('otype',1,'exclude',{{[false;false;false],[true;false;true]}},'sep',true));
assert(Zop.dims.out(1)>0 && Zop.dims.out(2)==0,'per block: rows %s, expected [>0 0]',mat2str(Zop.dims.out(:)'));
end                                                                         % DJ (CC), 12/07/2026: end


%% ======================== Part C: ODE and disjoint factors ==============
function case_C1()
% x1 o xo: the ODE factor is a factor without variables, the identity on
% R; same rows as monopmat_old, which merges it into the x1 factor
S = states();
Z = otimes(S.x1,S.xo);
s1 = polynomial({'s1'});
dg = struct('in',1,'out',0);
for ot = [1,2,3]
    Zop = monopmat(Z,dg,struct('otype',ot));
    assert(isequal(size(Zop.ops),[1,1]),'otype %d: one block row expected (no variable shared)',ot);
    blk = Zop.ops{1,1};
    assert(isequal(logical(full(blk.depmat.in)),[true;false]),'otype %d: factors on %s',ot,mat2str(full(blk.depmat.in)));
    expected = factor_rows({'s1'},S.dom(1,:),1,{[0;1]});
    if ot==2
        expected = factor_rows({'s1_1'},S.dom(1,:),1,{[0;1]});
    end
    match_rows(apply_block(blk,{s1,polynomial(1)}),expected,sprintf('otype %d',ot));
    P = Zop*Z.C;
    assert(isequal(size(P),[5,1]),'otype %d: Zop*Z.C has size %s',ot,mat2str(size(P)));
end
if exist('monopmat_old','file')==2                                          % DJ (CC), 11/28/2026
    Zm = monopmat_ref(Z,dg,struct());
    match_rows(apply_block(Zm.ops{1,1},{s1}),factor_rows({'s1'},S.dom(1,:),1,{[0;1]}),'monopmat_old');
end                                                                         % DJ (CC), 11/28/2026
end

function case_C2()
% x1(s1) o x3(s2): two factors (one on s1, one on s2), the same rows as
% the single factor on (s1,s2) of monopmat_old; otype 3 gives one block row
S = states();
Z = otimes(S.x1,S.x3);
s = polynomial({'s1','s2'});
expected = block_rows({factor_rows({'s1'},S.dom(1,:),1,{[0;1]}), ...
    factor_rows({'s2'},S.dom(2,:),2,{[0;1]})});
dg = struct('in',1,'out',0);
Zop = monopmat(Z,dg,struct('otype',3));
assert(isequal(size(Zop.ops),[1,1]),'otype 3: one block row expected');
blk = Zop.ops{1,1};
assert(isequal(logical(full(blk.depmat.in)),[true false;false true]),'factors on %s',mat2str(full(blk.depmat.in)));
match_rows(apply_block(blk,{s(1),s(2)^2}),expected,'monopmat');
if exist('monopmat_old','file')==2                                          % DJ (CC), 11/28/2026
    Zm = monopmat_ref(Z,dg,struct());
    match_rows(apply_block(Zm.ops{1,1},{s(1)*s(2)^2}),expected,'monopmat_old (2D factor)');
end                                                                         % DJ (CC), 11/28/2026
% Composes with coefficients that are not the identity
Z2 = 2*Z;
P = Zop*Z2.C;
match_rows(apply_block(P.ops{1,1},{s(1),s(2)^2}),cellfun(@(p) 2*p,expected,'UniformOutput',false),'Zop*(2*Z).C');
end


%% ======================== Part D: output space ==========================
function case_D1()
% With s3 output-only, each factor maps to its own variables and to s3;
% degs.out in the first factor mapping to each variable
S = states();
Z12 = mixed_bases(S);
out = struct('vars',{{'s1','s2','s3'}},'dom',S.dom);
Zop = monopmat(Z12,struct('in',0,'out',1),struct('otype',2,'out',out));
blk = Zop.ops{1,1};
% sopvar stores the output-only variables first: compare by name
[vars1,ord1] = sort(blk.ops{1,1}.vars.out);     ZL1 = blk.ops{1,1}.ZL(ord1);
[vars2,ord2] = sort(blk.ops{1,2}.vars.out);     ZL2 = blk.ops{1,2}.ZL(ord2);
assert(isequal(sort(blk.ops{1,1}.vars.in),{'s1'}) && isequal(vars1,{'s1','s3'}),'factor 1: variables');
assert(isequal(sort(blk.ops{1,2}.vars.in),{'s1','s2'}) && isequal(vars2,{'s1','s2','s3'}),'factor 2: variables');
assert(isequal(cellfun(@(c) c(:)',ZL1,'UniformOutput',false),{[0 1],[0 1]}),'factor 1: degs.out');
assert(isequal(cellfun(@(c) c(:)',ZL2,'UniformOutput',false),{0,[0 1],0}),'factor 2: degs.out');
assert(isequal(full(Zop.depmat.out),[2,1,2]),'otype 2: copies %s',mat2str(full(Zop.depmat.out)));
Zop = monopmat(Z12,0,struct('otype',1,'out',out));
assert(isequal(full(Zop.depmat.out),[1,1,1]),'otype 1: copies %s',mat2str(full(Zop.depmat.out)));
end

function case_D2()
% The ODE factor has no variables: no copy of the output-only s3
S = states();
out = struct('vars',{{'s1','s3'}},'dom',S.dom([1,3],:));
Zop = monopmat(otimes(S.x1,S.xo),0,struct('otype',2,'out',out));
blk = Zop.ops{1,1};
assert(isempty(blk.ops{1,2}.vars.out),'ODE factor: no output variables expected');
assert(isequal(full(Zop.depmat.out),[1,1]),'copies %s',mat2str(full(Zop.depmat.out)));
end


%% ======================== Part E: errors ================================
function case_E1()
S = states();
[Z12,Z21] = mixed_bases(S);
assert_err(@() monopmat(Z12+Z21,0),'same factors');
assert_err(@() monopmat(S.x1.*S.x1,0),'elementwise');
assert_err(@() monopmat(1,0),'polyopvar');
assert_err(@() monopmat(struct('dims',1,'vars',{{'s1'}},'dom',[0 1]),0),'polyopvar'); % DJ (CC), 11/28/2026
assert_err(@() monopmat(Z12,0,struct('out',struct('vars',{{'s1','s2'}},'dom',[0 1;0 1]))),'same domain');
id = 'PIESOS:unknownOption';
prev = warning('query',id);     warning('on',id);
restore = onCleanup(@() warning(prev));
lastwarn('');
monopmat(Z12,0,struct('otyp',2));
[~,wid] = lastwarn;
assert(strcmp(wid,id),'Expected warning %s for an unknown option, got "%s".',id,wid);
end

function assert_err(fn,txt)
try
    fn();
catch ME
    assert(contains(ME.message,txt),'Error "%s" does not contain "%s".',ME.message,txt);
    return
end
error('Expected an error containing "%s".',txt);
end
