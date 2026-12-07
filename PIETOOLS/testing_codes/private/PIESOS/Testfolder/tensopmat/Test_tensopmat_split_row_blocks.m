% Test_tensopmat_split_row_blocks.m -- verify Cnew =
% split_row_blocks(Cop,dims_new) for a 'tensopmat' object Cop
% (@tensopmat/split_row_blocks): the row-blocks of Cop split into the finer
% partition dims_new of its rows, for each type of block: 'tensopvar' (of
% one or several factors, on 1-3 spatial variables, and on ODE states),
% 'intop' (functionals), and matrices of type 'double', 'polynomial' or
% 'dpvar' acting on R; with empty blocks, and for random objects
% (rand_tensopmat).
%
% Values are checked against the definition: Cnew applied to an input
% (apply_op, or apply_poly of a 'polyopvar' with coefficients Cnew) must
% equal Cop applied to that input. Fields: dims.out = dims_new, depmat.out
% the row of the row-block of Cop that contains each new row-block, the
% other fields as in Cop; a row-block that is not split is kept as it is.
% The sums, products and inner products that split their operands are
% tested in Testfolder/polyopvar/Test_polyopvar_plus_elements.m,
% Test_polyopvar_times.m and Test_polyopvar_innerprod.m.

% DJ (CC), 12/06/2026: Initial coding;

tol = 1e-9;
rng(12062026);

%% 1. Pointwise operators on 1-3 spatial variables, with an ODE state
% P = M*[x1;x2;x3] has one row-block of 4 rows: x1 on s1, x2 on all
% variables, x3 an ODE state of size 2
for nvars = 1:3
    vars = arrayfun(@(i) ['s',num2str(i)],1:nvars,'UniformOutput',false);
    dom = [-(1:nvars)',(1:nvars)'];
    depmat = [[true,false(1,nvars-1)]; true(1,nvars); false(1,nvars)];
    x = polyopvar({'x1';'x2';'x3'},[1;1;2],vars,dom,depmat);
    vals = struct('x1',rand_poly([1,1],vars(1),2,3), ...
        'x2',rand_poly([1,1],vars,2,3),'x3',randn(2,1));
    P = randn(4)*x;
    msg = sprintf('1 (%d variables)',nvars);
    chk(isequal(P.C.dims.out,4),[msg,': M*x has one row-block']);
    dims_all = {[1;3],[2;2],[1;2;1],[1;1;1;1],4,[1,1,2]};
    for k=1:numel(dims_all)
        check_poly(P,dims_all{k},vals,tol,[msg,', dims_new ',mat2str(dims_all{k})]);
    end
    % Several row-blocks, only the first split: [M*x; x]
    check_poly([P;x],[1;3;1;1;2],vals,tol,[msg,', [M*x;x]']);
end

%% 2. Operators of several factors
pvar s1 s2
v = polyopvar({'x1';'x2'},{'s1','s2'},[0,1;-1,2],[1 0;1 1]);
vals = struct('x1',1+s1-2*s1^2,'x2',s1*s2-2+s2^2);
Mv = [2 1;0 3]*v;
check_poly(Mv.*Mv,[1;1],vals,tol,'2: (M*v).*(M*v)');
w = polyopvar({'x1';'x2';'x3'},{'s1','s2'},[0,1;-1,2],[1 0;1 1;0 1]);
vals.x3 = 3-s2;
Mw = randn(3)*w;
P = Mw.*Mw + Mw;                % columns of 1 and of 2 factors
dims_all = {[1;2],[2;1],[1;1;1]};
for k=1:numel(dims_all)
    check_poly(P,dims_all{k},vals,tol,['2: (M*w).*(M*w) + M*w, dims_new ',mat2str(dims_all{k})]);
end

%% 3. Functionals, constant terms
F = [1;2;3]*(v'*v);
chk(isa(F.C.ops{1},'intop'),'3: [1;2;3]*(v''*v) has intop blocks');
check_poly(F,[2;1],vals,tol,'3: [1;2;3]*(v''*v), dims_new [2;1]');
check_poly(F,[1;1;1],vals,tol,'3: [1;2;3]*(v''*v), dims_new [1;1;1]');
check_poly(Mv + [s1;1],[1;1],vals,tol,'3: M*v + [s1;1], a constant column');
check_poly(constant2polyopvar([1;2;3]),[1;2],struct(),tol,'3: constant [1;2;3]');

%% 4. Matrices acting on R: 'double', 'polynomial', 'dpvar', an empty block
pvar s t
dpvar a b
vars_st = struct('in',{cell(1,0)},'out',{{'s','t'}});
dom_ST = struct('in',zeros(0,2),'out',[0,1;-1,2]);
ops = {[1+s;s*t;2],     [a*s,1;b,t;3,a];
       [],              [s,t;1,2]};
C = tensopmat(ops,vars_st,dom_ST);
X = {2,[1;-1]};
dims_all = {[1;2;1;1],[2;1;2],[3;1;1],[1;1;1;2]};
for k=1:numel(dims_all)
    msg = ['4: native blocks, dims_new ',mat2str(dims_all{k})];
    Cnew = split_row_blocks(C,dims_all{k});
    check_fields(C,Cnew,dims_all{k},msg);
    chk(maxdiff(apply_op(Cnew,X),apply_op(C,X))<tol,[msg,': value']);
end

%% 5. Random operators: integral operators, otype(1) 1 or 2, on random
% subsets of the variables; random refinements. One term per block: a
% 'tensopvar' of several terms cannot be indexed (see split_row_blocks)
for rep=1:10
    p = randi([1,3]);   d = randi([1,3]);
    [C,info] = rand_tensopmat(p,d,randi([1,3]),randi([1,3]),[0,1],0.7,[],struct(),'s','t','rand',1,2);
    X = cell(1,d);
    for j=1:d
        X{j} = rand_poly([info.dims_in(j),1],info.vars_in_pool(info.sel_in{j}),1,3);
    end
    dims_new = rand_refinement(C.dims.out);
    msg = sprintf('5: random operator %d, dims.out %s, dims_new %s',rep,mat2str(C.dims.out'),mat2str(dims_new'));
    Cnew = split_row_blocks(C,dims_new);
    check_fields(C,Cnew,dims_new,msg);
    chk(maxdiff(apply_op(Cnew,X),apply_op(C,X))<tol,[msg,': value']);
end

%% 6. An object not yet checked (chkval false), and invalid inputs
C = Mv.C;       C.chkval = false;
Cnew = split_row_blocks(C,[1;1]);
chk(Cnew.chkval && isequal(Cnew.dims.out,[1;1]),'6: chkval false');
P = [Mv;v];
C = P.C;                        % row-blocks [2;1;1]
chk_error(@() split_row_blocks(C,[1;2;1]),'partition');         % across row-blocks
chk_error(@() split_row_blocks(C,[1;1;1]),'partition');         % 3 of 4 rows
chk_error(@() split_row_blocks(C,[1;1;1;1;1]),'partition');     % 5 of 4 rows
chk_error(@() split_row_blocks(C,[0;2;1;1]),'positive integers');
chk_error(@() split_row_blocks(C,[0.5;1.5;1;1]),'positive integers');
chk_error(@() split_row_blocks(C,[]),'positive integers');
chk_error(@() split_row_blocks(C,'ab'),'positive integers');
chk_error(@() split_row_blocks([2;1;1],C),'tensopmat');

fprintf('Test_tensopmat_split_row_blocks: all cases passed.\n')


%% Local functions
function check_poly(P,dims_new,vals,tol,msg)
% CHECK_POLY(P,DIMS_NEW,VALS,TOL,MSG) splits the coefficients of P and
% checks the fields and the value of P with the new coefficients.
%
% INPUTS
% - P:          'polyopvar' object;
% - dims_new:   array of positive integers, refinement of P.C.dims.out;
% - vals:       struct, the value of each state of P by name;
% - tol:        'double', tolerance on the difference of the values;
% - msg:        char, the name of the check;
C = P.C;
Cnew = split_row_blocks(C,dims_new);
check_fields(C,Cnew,dims_new,msg);
F = P;      F.C = Cnew;
xvals = cellfun(@(n) vals.(n),P.varname(:)','UniformOutput',false);
chk(maxdiff(apply_poly(F,xvals),apply_poly(P,xvals))<tol,[msg,': value']);
end

function check_fields(C,Cnew,dims_new,msg)
% CHECK_FIELDS(C,CNEW,DIMS_NEW,MSG) checks the fields of Cnew, the
% 'tensopmat' C with its row-blocks split as dims_new.
%
% INPUTS
% - C, Cnew:    'tensopmat' objects, before and after the split;
% - dims_new:   array of positive integers, the new row-blocks;
% - msg:        char, the name of the check;
dims_new = dims_new(:);
% Row-block of C containing each new row-block: that of its last row
rends = cumsum(dims_new);       rends_old = cumsum(C.dims.out(:));
blk_old = arrayfun(@(r) find(r<=rends_old,1),rends);
chk(isvalid(Cnew),[msg,': valid']);
chk(isequal(Cnew.dims.out,dims_new) && isequal(Cnew.depmat.out,C.depmat.out(blk_old,:)),[msg,': dims.out, depmat.out']);
chk(isequal(Cnew.dims.in,C.dims.in) && isequal(Cnew.depmat.in,C.depmat.in) ...
    && isequal(Cnew.vars,C.vars) && isequal(Cnew.dom,C.dom),[msg,': other fields']);
chk(isequal(cellfun('isempty',Cnew.ops),cellfun('isempty',C.ops(blk_old,:))),[msg,': empty blocks']);
is_kept = dims_new==C.dims.out(blk_old);
chk(same_blocks(Cnew.ops(is_kept,:),C.ops(blk_old(is_kept),:)),[msg,': row-blocks not split kept']);
end

function is_same = same_blocks(A,B)
% IS_SAME = SAME_BLOCKS(A,B) is true if the cells A and B hold the same
% blocks. polynomial/isequal compares elementwise (isequal of a cell with a
% matrix 'polynomial' is false), so such blocks are compared by class,
% size and difference.
%
% INPUTS
% - A, B:   cells of blocks of a 'tensopmat' object;
%
% OUTPUTS
% - is_same:    logical, true if the blocks are the same;
is_same = isequal(size(A),size(B));
for k=1:numel(A)
    if ~is_same
        break
    elseif isa(A{k},'polynomial') || isa(A{k},'dpvar')
        is_same = strcmp(class(A{k}),class(B{k})) && isequal(size(A{k}),size(B{k})) ...
            && maxdiff(A{k},B{k})==0;
    else
        is_same = isequal(A{k},B{k});
    end
end
end

function dims_new = rand_refinement(dims_old)
% DIMS_NEW = RAND_REFINEMENT(DIMS_OLD) splits each row-block at a random
% subset of its rows.
%
% INPUTS
% - dims_old:   p x 1 array of positive integers, the row-blocks;
%
% OUTPUTS
% - dims_new:   q x 1 array of positive integers, a refinement of dims_old;
dims_new = cell(numel(dims_old),1);
for k=1:numel(dims_old)
    cuts = sort(randperm(dims_old(k)-1,randi([0,dims_old(k)-1])));
    dims_new{k} = diff([0,cuts,dims_old(k)])';
end
dims_new = vertcat(dims_new{:});
end

function d = maxdiff(A,B)
% D = MAXDIFF(A,B) returns the largest absolute coefficient of A-B.
%
% INPUTS
% - A, B:   arrays of type 'double', 'polynomial' or 'dpvar' of equal size;
%
% OUTPUTS
% - d:      'double', the largest absolute coefficient of A-B (0 if none);
D = A-B;
if isa(D,'dpvar')
    cf = D.C;
elseif isa(D,'polynomial')
    cf = D.coefficient;
else
    cf = D;
end
d = max([0;abs(full(cf(:)))]);
end

function chk(cond,msg)
% CHK(COND,MSG) throws an error with message MSG if COND is false.
%
% INPUTS
% - cond:   'logical' scalar, the condition to check;
% - msg:    char, the name of the check;
if ~cond
    error('Test_tensopmat_split_row_blocks:fail','FAILED: %s',msg);
end
fprintf('  passed: %s\n',msg);
end

function chk_error(fn,expected)
% CHK_ERROR(FN,EXPECTED) checks that calling FN throws an error whose
% message contains EXPECTED.
%
% INPUTS
% - fn:         function handle without inputs;
% - expected:   char, a part of the expected error message;
try
    fn();
catch ME
    if ~contains(ME.message,expected)
        error('Test_tensopmat_split_row_blocks:fail','FAILED: wrong error "%s", expected "%s"',ME.message,expected);
    end
    fprintf('  passed: error "%s"\n',expected);
    return
end
error('Test_tensopmat_split_row_blocks:fail','FAILED: no error, expected "%s"',expected);
end
