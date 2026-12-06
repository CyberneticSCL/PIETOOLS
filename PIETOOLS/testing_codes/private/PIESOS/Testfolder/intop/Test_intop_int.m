% Test_intop_int.m -- verify KCop = int(Kop,vars,dom) for an 'intop'
% object Kop (@intop/int): a functional is constant in every variable, so
% its integral is Kop times the volume of the domain of integration.
%
% Values are checked against the definition: KCop applied to the factors
% of its input (apply_op) must equal the volume times the 'polynomial'
% integral (multipoly int) defining Kop*x, here int_0^2 x(s)^2 ds. The use
% by @tensopmat/int and @polyopvar/int is tested in
% Testfolder/polyopvar/Test_polyopvar_int.m (cases 8, 9).

% DJ (CC), 12/05/2026: Initial coding;

tol = 1e-9;
pvar s s1 s2 t
dpvar c
xv = 1+s-s^2/2;
u = polyopvar('x',s,[0,2]);
G = u'*u;
Kop = G.C.ops{1};                       % int_0^2 x(s)^2 ds
ref = int(xv^2,s,0,2);
chk(maxdiff(apply_op(Kop,{xv,xv}),ref)<tol,'0: reference value of Kop');

%% 1. No variables: unchanged
chk(isequal(int(Kop),Kop),'1: int(Kop) = Kop');
chk(isequal(int(Kop,cell(1,0),zeros(0,2)),Kop),'1: empty variables');

%% 2. Factor: the volume of the domain
KC = int(Kop,'t',[0,3]);
chk(isa(KC,'intop') && isequal(size(KC),size(Kop)),'2: an intop of the same size');
chk(maxdiff(apply_op(KC,{xv,xv}),3*ref)<tol,'2: one variable on [0,3]: factor 3');
chk(isequal(KC.intmat,Kop.intmat) && isequal(KC.vars,Kop.vars) && isequal(KC.Z,Kop.Z),'2: same terms, variables, monomials');
KC = int(Kop,[s1;s2],[0,1;-1,2]);
chk(maxdiff(apply_op(KC,{xv,xv}),3*ref)<tol,'2: pvars s1, s2 on [0,1]x[-1,2]: factor 3');
KC = int(Kop,{'s'},[0,0.5]);
chk(maxdiff(apply_op(KC,{xv,xv}),0.5*ref)<tol,'2: a dummy variable of Kop: factor 0.5');
KC = int(Kop,{'t'},[0,1]);
chk(isequal(KC,Kop),'2: unit interval: unchanged');

%% 3. Decision variables
Kc = c*Kop;
KC = int(Kc,'t',[1,3]);
chk(maxdiff(apply_op(KC,{xv,xv}),2*c*ref)<tol,'3: kernel c: factor 2');

%% 4. Invalid inputs
chk_error(@() int(Kop,'t'),'Intervals of integration must be specified');
chk_error(@() int(Kop,{'t','t'},[0,1;0,1]),'distinct names');
chk_error(@() int(Kop,'t',[0,1,2]),'N x 2 array');
chk_error(@() int(Kop,s^2,[0,1]),'distinct names');

fprintf('Test_intop_int: all cases passed.\n')


%% Local functions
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
    error('Test_intop_int:fail','FAILED: %s',msg);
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
        error('Test_intop_int:fail','FAILED: wrong error "%s", expected "%s"',ME.message,expected);
    end
    fprintf('  passed: error "%s"\n',expected);
    return
end
error('Test_intop_int:fail','FAILED: no error, expected "%s"',expected);
end
