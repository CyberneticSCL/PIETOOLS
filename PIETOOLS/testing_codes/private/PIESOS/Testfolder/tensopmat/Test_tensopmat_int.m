% Test_tensopmat_int.m -- verify KCop = int(Cop,vars,dom) for a
% 'tensopmat' object Cop (@tensopmat/int): the integral of Cop over all
% its output variables, for each type of block: 'tensopvar' (integrated
% over all copies), 'intop' (a functional, constant in all variables),
% and matrices of type 'double', 'polynomial' or 'dpvar' acting on R
% (integrated as polynomials), alone in a row or with other blocks.
%
% Values are checked against the definition: KCop applied to an input
% (apply_op) must equal the 'polynomial' integral (multipoly int) of Cop
% applied to that input. The 'polyopvar' cases are in
% Testfolder/polyopvar/Test_polyopvar_int.m.

% DJ (CC), 12/05/2026: Initial coding;

tol = 1e-9;
pvar s t
dpvar c
xv = 1+s-s^2/2;
u = polyopvar('x',s,[0,2]);
Iop = u.C.ops{1};                       % identity on L2[s], s in [0,2]
sp_R = struct('in',{cell(1,0)},'out',{{'s'}});
dom_R = struct('in',zeros(0,2),'out',[0,2]);

%% 1. A row of matrices acting on R
C = tensopmat({s^2*[1;2]},sp_R,dom_R);
KC = int(C);
chk(isempty(KC.vars.out) && isequal(size(KC.depmat.out),[1,0]) && isequal(KC.dims,C.dims),'1: no output variables, same dims');
chk(maxdiff(KC.ops{1},[8/3;16/3])<tol,'1: int s^2*[1;2] over [0,2]');
K2 = int(C,s,[0,2]);        K3 = int(C,'s');
chk(maxdiff(K2.ops{1},KC.ops{1})<tol && maxdiff(K3.ops{1},KC.ops{1})<tol,'1: forms of vars');
C = tensopmat({c*s},sp_R,dom_R);
chk(maxdiff(int(C).ops{1},2*c)<tol,'1: dpvar c*s: 2*c');
C = tensopmat({[1+s, 3]},sp_R,dom_R);
chk(maxdiff(int(C).ops{1},[4, 6])<tol,'1: row [1+s, 3]: constant 3 times b-a');

%% 2. A row with an operator and matrices acting on R
C = tensopmat({Iop, 1-s, 3, c*s});
KC = int(C);
X = {xv, 1, 1, 1};
ref = int(apply_op(C,X),s,0,2);
chk(maxdiff(apply_op(KC,X),ref)<tol,'2: [I, 1-s, 3, c*s]: value');
chk(isa(KC.ops{1},'intop') && isequal(KC.ops{1},int(Iop)),'2: operator block as tensopvar int');
K2 = tensopmat(KC.ops);
chk(isequal(K2.vars,KC.vars) && isequal(K2.dom,KC.dom) && isequal(K2.depmat,KC.depmat) && isequal(K2.dims,KC.dims),'2: fields as set by initialize');

%% 3. Rows on different variables, operators to R, empty blocks
x0 = polyopvar('x0');
P = [u^2+1; x0*u; x0; s*u];
C = P.C;
KC = int(C);
chk(isequal(size(KC.ops),size(C.ops)) && isequal(cellfun('isempty',KC.ops),cellfun('isempty',C.ops)),'3: same blocks, empty blocks kept');
chk(isequal(KC.ops{3,2},2*C.ops{3,2}) && isa(KC.ops{3,2},'tensopvar'),'3: operator to R kept, times b-a');
% Evaluate through the polyopvar: F.C = int(P.C)
F = P;      F.C = KC;
vals = {xv,3};          % order of P.varname: x, x0
chk(isequal(P.varname,{'x';'x0'}),'3: order of the states');
ref = int(apply_poly(P,vals),s,0,2);
chk(maxdiff(apply_poly(F,vals),ref)<tol,'3: value');

%% 4. Functionals: constant in all variables
G = u'*u;
C = G.C;
chk(isequal(int(C),C),'4: functional, no variables');
KC = int(C,{'t'},[0,3]);
chk(isa(KC.ops{1},'intop') && maxdiff(apply_poly(setC(G,KC),{xv}),3*int(xv^2,s,0,2))<tol,'4: functional, extra variable: factor 3');

%% 5. Several copies
Puu = otimes(u,u);
C = Puu.C;
KC = int(C);
chk(maxdiff(apply_poly(setC(Puu,KC),{xv}),int(xv,s,0,2)^2)<tol,'5: tensor product, both copies');
chk_error(@() int(tensopmat({C.ops{1}, s})),'several copies');
chk(maxdiff(apply_op(int(tensopmat({C.ops{1}, 3})),{{xv,xv},1}),int(xv,s,0,2)^2+3*4)<tol,'5: constant in a row with 2 copies: (b-a)^2');

%% 6. Invalid inputs
v = polyopvar({'x1';'x2'},{'s1','s2'},[0,1;-1,2],[1 0;1 1]);
C = v.C;
chk_error(@() int(C,{'s1'},[0,1]),'Partial integrals');
chk_error(@() int(C,{'s1','s2'},[0,1;0,2]),'full domain');
chk_error(@() int(C,{'s1','s2'},{0,1;-1,2}),'N x 2 array');
chk_error(@() int(C,1),'pvar');

fprintf('Test_tensopmat_int: all cases passed.\n')


%% Local functions
function F = setC(P,KC)
% F = SETC(P,KC) returns the 'polyopvar' P with operators KC.
%
% INPUTS
% - P:      'polyopvar' object;
% - KC:     'tensopmat' object with as many column-blocks as P.Z rows;
%
% OUTPUTS
% - F:      'polyopvar' object with F.C = KC and the monomials of P;
F = P;
F.C = KC;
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
    error('Test_tensopmat_int:fail','FAILED: %s',msg);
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
        error('Test_tensopmat_int:fail','FAILED: wrong error "%s", expected "%s"',ME.message,expected);
    end
    fprintf('  passed: error "%s"\n',expected);
    return
end
error('Test_tensopmat_int:fail','FAILED: no error, expected "%s"',expected);
end
