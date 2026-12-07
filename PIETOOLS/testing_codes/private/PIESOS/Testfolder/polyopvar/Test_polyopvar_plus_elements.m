% Test_polyopvar_plus_elements.m -- verify sums and matrix products of
% elements of a vector 'polyopvar' object, e.g. v(1)+1 for v = [x1;x2].
% Such elements keep all monomials of v, so the coefficient operator has
% columns without blocks (x2 in v(1)), whose input space only the fields
% of the 'tensopmat' fix: lifting the output (@tensopmat/lift_output) and
% a matrix product (@tensopmat/mtimes) rebuilt it with initialize, which
% errored "Input dimensions of the operator are ambiguous."
%
% Values are checked against the definition: P evaluated at polynomial
% state values (apply_poly) must equal the same expression in these
% values. Covered: sums with constants, functions of the spatial
% variables and other elements, on two spatial variables; elements of a
% vector with an ODE state (outputs R and L2); elementwise products that
% leave monomials without blocks; matrix products; the fields kept by
% @tensopmat/initialize; and the use of such sums in an SOS program.
% Section 7: sums of operands with the same number of rows in different
% row-blocks of C (v + [1;2], v.C.dims.out = [1;1] and [1;2] one block of
% 2 rows), which errored "Matrix dimensions of the operators must match."
% in @tensopmat/plus until common_outputs split them (12/06).

% DJ (CC), 12/05/2026: Initial coding;
% DJ (CC), 12/06/2026: Section 7, operands in different row-blocks;

tol = 1e-9;
pvar s s1 s2

%% 1. Sums with elements of v = [x1(s1); x2(s1,s2)]
v = polyopvar({'x1';'x2'},{'s1','s2'},[0,1;-1,2],[1 0;1 1]);
X1 = 1+2*s1;        X2 = s1-3*s2+s1*s2;
xv = name_vals(v,{'x1','x2'},{X1,X2});
w = [v(1);v(2)]+1;
Plist = {v(1)+1, v(2)+1, v(1)^2+1, [v(1)^2;v(1)]+1, v(1)^2+s1, ...
         v(1)^2+v(2), v(2)+v(1)^2, v(1)-1, 1+v(1), 2*v(1)+v(1)^2, ...
         v(1)*v(2)+1, v(1)*s2+1, w(1)+v(2), v(1)+v(2)^2+s1*s2};
Rlist = {X1+1, X2+1, X1^2+1, [X1^2+1;X1+1], X1^2+s1, ...
         X1^2+X2, X1^2+X2, X1-1, X1+1, 2*X1+X1^2, ...
         X1*X2+1, X1*s2+1, X1+1+X2, X1+X2^2+s1*s2};
for k=1:numel(Plist)
    chk(maxdiff(apply_poly(Plist{k},xv),Rlist{k})<tol,sprintf('1: sum %d',k));
end

%% 2. Elements of a vector with an ODE state y and a PDE state x(s)
q = polyopvar({'y';'x'},{'s'},[0,1],[0;1]);
Y = 2;              X = 1-s^2;
xq = name_vals(q,{'y','x'},{Y,X});
Plist = {q(1)+q(2), q(2)^2+q(1), q(1)^2+1, q(1)+s, [q(1);q(2)]+q(1)};
Rlist = {Y+X, X^2+Y, Y^2+1, Y+s, [2*Y;X+Y]};
for k=1:numel(Plist)
    chk(maxdiff(apply_poly(Plist{k},xq),Rlist{k})<tol,sprintf('2: ODE and PDE state, sum %d',k));
end

%% 3. Elementwise products leave monomials without blocks
P = [v(1);v(2)].*[v(2);v(1)];
chk(any(all(cellfun('isempty',P.C.ops),1)),'3: [v1;v2].*[v2;v1] has a monomial without blocks');
chk(maxdiff(apply_poly(P+1,xv),[X1*X2+1;X2*X1+1])<tol,'3: [v1;v2].*[v2;v1] + 1');

%% 4. Matrix products
Plist = {[1 1]*[v(1)^2;v(2)], [1 2]*[v(1)^2;v(1)], [1 1]*[v(1)^2;v(1)^2], ...
         [1 1]*P, [1 -1]*[v(1);v(2)], [1 1]*[q(1)^2;q(2)]};
Rlist = {X1^2+X2, X1^2+2*X1, 2*X1^2, 2*X1*X2, X1-X2, []};
for k=1:numel(Plist)
    if k==numel(Plist)
        chk(maxdiff(apply_poly(Plist{k},xq),Y^2+X)<tol,sprintf('4: matrix product %d',k));
    else
        chk(maxdiff(apply_poly(Plist{k},xv),Rlist{k})<tol,sprintf('4: matrix product %d',k));
    end
end

%% 5. @tensopmat/initialize keeps the stored input space of a column
% without blocks; without stored fields such a column is ambiguous
C = v(1).C;
is_empty_col = all(cellfun('isempty',C.ops),1);
chk(any(is_empty_col),'5: v(1).C has a column without blocks');
C2 = C;     C2.chkval = false;      % '.' assignment: fields unchecked
C2 = initialize(C2);
% The output side is rebuilt from the blocks, as before (here without the
% variable s2 of degree 0); the input side is kept
chk(isequal(C2.dims.in,C.dims.in) && isequal(C2.vars.in,C.vars.in) && isequal(C2.dom.in,C.dom.in) && isequal(C2.depmat.in,C.depmat.in),'5: initialize keeps dims.in, vars.in, dom.in, depmat.in');
chk_error(@() tensopmat(C.ops),'ambiguous');
C3 = C;     C3.dims.in = C.dims.in(1);      % fields not set for all columns
chk_error(@() initialize(C3),'ambiguous');

%% 6. In an SOS program: min gam s.t. gam + int(P) >= 0 for
% P = 2*x1^2 + 2*x2^2 + x1*(x2-2) + x2*(x1+2), whose minimum is -2
% (x1 = 1, x2 = -1), so gam = 2 on s in [0,1]. P has no constant term:
% if int(P) had one, an 'intop' on the constant monomial, gam + int(P)
% would error (@tensopmat/plus cannot add it to a 'dpvar' block)
z = polyopvar({'x1';'x2'},{'s'},[0,1],[1;1]);
dpvar gam
P = 2*z(1)^2 + 2*z(2)^2 + z(1)*(z(2)-2) + z(2)*(z(1)+2);
chk(maxdiff(apply_poly(P,name_vals(z,{'x1','x2'},{1,-1})),-2)<tol,'6: P at its minimizer');
sol_opts.simplify = true;
prog = piesos_program(z,gam);
prog = piesos_setobj(prog,gam);
prog = piesos_ineq(prog,gam+int(P));
evalc('prog_sol = piesos_solve(prog,sol_opts);');
gam_val = double(piesos_getsol(prog_sol,gam));
fprintf('  6: gam = %.6f; exact 2\n',gam_val);
chk(abs(gam_val-2)<1e-4,'6: SOS bound gam = 2');

%% 7. Same number of rows in different row-blocks: split to the common
% refinement. v, q and M*v (one block of 2 rows) as above
M = [2 0; 0 1];     N = [1 1; 0 3];
A3 = [M*v; v(1)^2];                 % row-blocks [2;1]
B3 = [v(1)^2; N*v];                 % row-blocks [1;2]
% Row-blocks [3;1] and [1;3]: refinement [1;2;1], whose middle block
% takes two rows from inside a block of each (rows 2:3 of A4's first, 1:2
% of B4's second)
A4 = [diag([2 1 3])*[v(1);v(2);v(2)]; v(1)];
B4 = [v(1); [1 0 0;0 2 0;0 0 1]*[v(2);v(1);v(2)]];
Mv = M*v;
chk(isequal(A3.C.dims.out,[2;1]) && isequal(B3.C.dims.out,[1;2]) && isequal(Mv.C.dims.out,2) ...
    && isequal(A4.C.dims.out,[3;1]) && isequal(B4.C.dims.out,[1;3]),'7: row-blocks of the operands as intended');
Plist = {v+[1;2], [1;2]+v, M*v+v, v+M*v, [v(1)^2;v(2)]+M*v, A3+B3, ...
         B3-A3, A4+B4};
Rlist = {[X1+1;X2+2], [X1+1;X2+2], [3*X1;2*X2], [3*X1;2*X2], ...
         [X1^2+2*X1;2*X2], [X1^2+2*X1;X1+2*X2;X1^2+3*X2], ...
         [X1^2-2*X1;X1;3*X2-X1^2], [3*X1;2*X2;2*X1+3*X2;X1+X2]};
for k=1:numel(Plist)
    chk(maxdiff(apply_poly(Plist{k},xv),Rlist{k})<tol,sprintf('7: sum %d',k));
end
% With the ODE state y: q = [y; x(s)]
Plist = {q+[1;2], [q(2);q(1)]+N*q};
Rlist = {[Y+1;X+2], [X+Y+X;Y+3*X]};
for k=1:numel(Plist)
    chk(maxdiff(apply_poly(Plist{k},xq),Rlist{k})<tol,sprintf('7: ODE and PDE state, sum %d',k));
end
% The sum is in the common refinement; each row keeps its own output
% variables (v(1) on s1 only, unless the other operand depends on s2)
P = v+[1;2];
chk(isequal(P.C.dims.out,[1;1]) && isequal(P.depmat.out,v.depmat.out),'7: v+[1;2] in row-blocks [1;1] on the variables of v');
P = A4+B4;
chk(isequal(P.C.dims.out,[1;2;1]),'7: A4+B4 in row-blocks [1;2;1]');
% Functionals: one block of 2 rows plus two blocks of 1 row; a 'dpvar'
% constant (one block of 2 rows), which only a functional takes
F = M*[int(v(1)^2); int(v(2))] + [int(v(2)); int(v(1))];
I1sq = double(int(X1^2,s1,0,1));
I1 = double(int(X1,s1,0,1));
I2 = double(int(int(X2,s1,0,1),s2,-1,2));
chk(maxdiff(apply_poly(F,xv),[2*I1sq+I2;I2+I1])<tol,'7: functionals in different row-blocks');
dpvar a b
Fv = [int(v(1)); int(v(2))];
chk(maxdiff(apply_poly(Fv+[a;b],xv),[I1+a;I2+b])<tol,'7: functionals plus a dpvar vector');
chk(maxdiff(apply_poly([a;b]-M*Fv,xv),[a-2*I1;b-I2])<tol,'7: dpvar vector minus functionals');
% Different numbers of rows still error in @polyopvar/plus
chk_error(@() [v;v(1)]+v,'Dimensions of the polynomials to add must match');
% In an SOS program: (z+[1;-1]).*z has x1^2+x1+x2^2-x2 >= -1/2 (at
% x1 = -1/2, x2 = 1/2) as sum, so gam = 1/2 on s in [0,1]
dpvar gam2
P = [1 1]*((z+[1;-1]).*z);
chk(maxdiff(apply_poly(P,name_vals(z,{'x1','x2'},{-0.5,0.5})),-0.5)<tol,'7: P at its minimizer');
prog = piesos_program(z,gam2);
prog = piesos_setobj(prog,gam2);
prog = piesos_ineq(prog,gam2+int(P));
evalc('prog_sol = piesos_solve(prog,sol_opts);');
gam_val = double(piesos_getsol(prog_sol,gam2));
fprintf('  7: gam = %.6f; exact 0.5\n',gam_val);
chk(abs(gam_val-0.5)<1e-4,'7: SOS bound gam = 1/2');

fprintf('Test_polyopvar_plus_elements: all cases passed.\n')


%% Local functions
function vals = name_vals(F,names,values)
% VALS = NAME_VALS(F,NAMES,VALUES) orders the values of the states named
% NAMES as F.varname, for apply_poly.
%
% INPUTS
% - F:      'polyopvar' object;
% - names:  1 x p 'cellstr', the names of the states;
% - values: 1 x p 'cell', the value of each state;
%
% OUTPUTS
% - vals:   p x 1 'cell', the values in the order of F.varname;
[~,idcs] = ismember(F.varname,names);
vals = reshape(values(idcs),[],1);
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
    error('Test_polyopvar_plus_elements:fail','FAILED: %s',msg);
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
        error('Test_polyopvar_plus_elements:fail','FAILED: wrong error "%s", expected "%s"',ME.message,expected);
    end
    fprintf('  passed: error "%s"\n',expected);
    return
end
error('Test_polyopvar_plus_elements:fail','FAILED: no error, expected "%s"',expected);
end
