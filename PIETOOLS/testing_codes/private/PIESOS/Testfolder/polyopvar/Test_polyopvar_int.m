% Test_polyopvar_int.m -- verify F = int(P,vars,dom) for a 'polyopvar'
% object P (@polyopvar/int, through @tensopmat/int): the integral of P
% over all its output variables, a functional.
%
% Values are checked against the definition, not against another routine
% of the class: F evaluated at a state value (apply_poly) must equal the
% 'polynomial' integral (multipoly int) of P evaluated at that value, over
% each copy of each output variable. Covered: powers u^p, constants and
% polynomial weights, vector-valued P and states, a row constant in a
% variable of integration (factor b-a), two spatial variables on
% different domains, tensor products (several copies), functionals, an
% extra variable of integration, decision variables, the state of a PIE
% (u = T*v, a Volterra operator), the use of F in an SOS program
% (PIESOS_DEMO4: the L4 Poincare constant, with int(u^4) instead of
% u_q'*u_q, u_q = u.^2), three spatial variables (states on different
% subsets of them, tensor products, a 3D PIE state, an SOS program), and
% invalid inputs.

% DJ (CC), 12/05/2026: Initial coding;
% DJ (CC), 12/05/2026: Case 12, three spatial variables;

tol = 1e-9;
pvar s s1 s2 t

%% 1. Powers u^p of a scalar state on [0,2]
u = polyopvar('x',s,[0,2]);
xvals = {1+s-s^2/2, 2-s^3, 0.5*s};
for p=1:5
    P = u^p;
    F = int(P,s,[0,2]);
    chk(isa(F,'polyopvar') && isequal(F.matdim,[1,1]),sprintf('1: u^%d size',p));
    chk(isempty(F.vars.out) && isequal(size(F.depmat.out),[1,0]) && isequal(F.Z,P.Z),sprintf('1: u^%d no output variables, same monomials',p));
    for k=1:numel(xvals)
        ref = int(xvals{k}^p,s,0,2);
        chk(maxdiff(apply_poly(F,xvals(k)),ref)<tol,sprintf('1: int u^%d, value %d',p,k));
    end
    chk(maxdiff(apply_poly(int(u.^p,s,[0,2]),xvals(1)),int(xvals{1}^p,s,0,2))<tol,sprintf('1: int u.^%d',p));
end

%% 2. Forms of the inputs: defaults, names, pvars
P = u^3 - 2*u;
F = int(P,s,[0,2]);
chk(isequal(int(P),F),'2: int(P) = int(P,s,dom)');
chk(isequal(int(P,'s'),F) && isequal(int(P,{'s'},[0,2]),F) && isequal(int(P,s),F),'2: vars as char, cellstr, pvar');

%% 3. Constants and polynomial weights
Plist = {u^2+1, s*u^3-s^2, (1-s)*u, 3-u^2};
flist = {@(x) x^2+1, @(x) s*x^3-s^2, @(x) (1-s)*x, @(x) 3-x^2};
for k=1:numel(Plist)
    F = int(Plist{k},s,[0,2]);
    for l=1:numel(xvals)
        chk(maxdiff(apply_poly(F,xvals(l)),int(flist{k}(xvals{l}),s,0,2))<tol,sprintf('3: weight/constant %d, value %d',k,l));
    end
end

%% 4. Vector-valued P and a vector-valued state
P = [u^2; u; s*u^3];
F = int(P,s,[0,2]);
chk(isequal(F.matdim,[3,1]) && isempty(F.vars.out),'4: vector P, size');
xv = xvals{1};
chk(maxdiff(apply_poly(F,{xv}),int([xv^2; xv; s*xv^3],s,0,2))<tol,'4: vector P, value');
w = polyopvar('y',2,s,[0,2]);
wv = [1+s; s^2-1];
F = int(w);
chk(isequal(F.matdim,[2,1]) && maxdiff(apply_poly(F,{wv}),int(wv,s,0,2))<tol,'4: vector state, int w');
P = [w(1)*w(2); w(2)^2];
chk(maxdiff(apply_poly(int(P),{wv}),int([wv(1)*wv(2); wv(2)^2],s,0,2))<tol,'4: vector state, products');

%% 5. A row constant in the variable of integration: factor b-a
x0 = polyopvar('x0');
P = [x0; u; x0*u];
F = int(P,s,[0,2]);
vals = name_vals(F,{'x','x0'},{xv,3});
chk(maxdiff(apply_poly(F,vals),[2*3; int(xv,s,0,2); 3*int(xv,s,0,2)])<tol,'5: [x0;u;x0*u] -> [(b-a)*x0; int u; x0*int u]');

%% 6. Two spatial variables on different domains
v = polyopvar({'x1';'x2'},{'s1','s2'},[0,1;-1,2],[1 0;1 1]);
x1v = 1+s1;     x2v = s1*s2-1;
P = [v(1)^2; v(1)*v(2); v(2)^3; s2*v(2); 2*v(2)-s1*s2];
F = int(P,[s1;s2],[0,1;-1,2]);
chk(isequal(F.matdim,[5,1]) && isempty(F.vars.out),'6: two variables, size');
Pv = [x1v^2; x1v*x2v; x2v^3; s2*x2v; 2*x2v-s1*s2];      % row 1 constant in s2
ref = int(int(Pv,s1,0,1),s2,-1,2);
chk(maxdiff(apply_poly(F,{x1v,x2v}),ref)<tol,'6: two variables, value');
chk(isequal(int(P,{'s2','s1'},[-1,2;0,1]),F),'6: variables in another order');
% v(1) keeps s2 in vars.out (depmat.out 0): not integrated over by default
chk(maxdiff(apply_poly(int(v(1)^3),{x1v,x2v}),int(x1v^3,s1,0,1))<tol,'6: P on s1 only, default vars');
chk(isequal(int(v(1)^3,s1,[0,1]),int(v(1)^3)),'6: P on s1 only, int over s1 is not partial');
chk(maxdiff(apply_poly(int(v(1)^3,[s1;s2],[0,1;-1,2]),{x1v,x2v}),3*int(x1v^3,s1,0,1))<tol,'6: P on s1 only, s2 included: factor 3');

%% 7. Tensor products: every copy is integrated over
P = otimes(u,u);
Y = apply_poly(P,{xv});         % a function of the copies s_1, s_2
ref = int(int(Y,polynomial({'s_1'}),0,2),polynomial({'s_2'}),0,2);
chk(maxdiff(ref,int(xv,s,0,2)^2)<tol,'7: reference (int u)^2');
chk(maxdiff(apply_poly(int(P,s,[0,2]),{xv}),ref)<tol,'7: int otimes(u,u) = (int u)^2');
P = otimes(u,u^2);
chk(maxdiff(apply_poly(int(P),{xv}),int(xv,s,0,2)*int(xv^2,s,0,2))<tol,'7: int otimes(u,u^2)');
P = [otimes(u,u); u^2];         % rows with 2 and 1 copies of s
chk(maxdiff(apply_poly(int(P),{xv}),[int(xv,s,0,2)^2; int(xv^2,s,0,2)])<tol,'7: rows with different numbers of copies');

%% 8. Functionals and an extra variable of integration
G = u'*u - 1;
chk(isequal(int(G),G),'8: int of a functional over no variables');
chk(maxdiff(apply_poly(int(G,s,[0,2]),{xv}),2*(int(xv^2,s,0,2)-1))<tol,'8: functional, constant in s: factor 2');
F = int(u^2,{'s','t'},[0,2;0,3]);
chk(maxdiff(apply_poly(F,{xv}),3*int(xv^2,s,0,2))<tol,'8: extra variable t on [0,3]: factor 3');

%% 9. Decision variables
dpvar c
P = [c*(u'*u); u^2];
F = int(P,s,[0,2]);
Y = apply_poly(F,{xv});
chk(maxdiff(Y,[2*c*int(xv^2,s,0,2); int(xv^2,s,0,2)])<tol,'9: functional with a decision variable, factor 2');
F = c*int(u^2) + 2*int(u^4);
chk(maxdiff(apply_poly(F,{xv}),c*int(xv^2,s,0,2)+2*int(xv^4,s,0,2))<tol,'9: c*int(u^2) + 2*int(u^4)');

%% 10. The state of a PIE: u = T*v, (T*v)(s) = int_0^s v(t) dt
L = 1;
uu = pde_var(s,[0,L],1);
PIE = convert(subs(uu,s,0)==0,'nonlinear');
vs = PIE.x;
up = PIE.T*vs;
us = diff(up,s);
for k=1:2
    vv = xvals{k};
    uv = int(subs(vv,s,t),t,0,s);
    chk(maxdiff(apply_poly(us,{vv}),vv)<tol,sprintf('10: u_s = v, value %d',k));
    for p=[2,4]
        Fp = int(up^p,s,[0,L]);
        Fq = up.^(p/2);     Fq = Fq'*Fq;            % the form of PIESOS_DEMO4
        ref = int(uv^p,s,0,L);
        chk(maxdiff(apply_poly(Fp,{vv}),ref)<tol,sprintf('10: int (T*v)^%d, value %d',p,k));
        chk(maxdiff(apply_poly(Fq,{vv}),ref)<tol,sprintf('10: u_q''*u_q, p=%d, value %d',p,k));
    end
end

%% 11. In an SOS program: L4 Poincare constant (PIESOS_DEMO4), both forms
p = 4;
dpvar gam
ineq_opts.degs = struct('in',1,'out',4);
ineq_opts.psatz = 1;
sol_opts.simplify = true;
consts = zeros(1,2);
for k=1:2
    if k==1
        int_u = int(up^p,s,[0,L]);              int_us = int(us^p,s,[0,L]);
    else
        u_q = up.^(p/2);        us_q = us.^(p/2);
        int_u = u_q'*u_q;       int_us = us_q'*us_q;
    end
    prog = piesos_program(vs,gam);
    prog = piesos_setobj(prog,gam);
    prog = piesos_ineq(prog,gam*int_us-int_u,ineq_opts);
    evalc('prog_sol = piesos_solve(prog,sol_opts);');
    consts(k) = double(piesos_getsol(prog_sol,gam))^(1/p);
end
pi_p = 2*pi*(p-1)^(1/p)/(p*sin(pi/p));
fprintf('  11: Poincare bound %.6f with int(u^4), %.6f with u_q''*u_q; exact %.6f\n',consts(1),consts(2),2*L/pi_p);
chk(abs(consts(1)-consts(2))<1e-4,'11: same bound with int(u^4) as with u_q''*u_q');
chk(consts(1)>=2*L/pi_p-1e-4 && consts(1)<2*L/pi_p+1e-2,'11: bound close to and above the exact constant');

%% 12. Three spatial variables, on different domains
% States on (s1,s2,s3), (s1,s3) and s2. A row constant in a variable is
% multiplied by the length of its interval, e.g. 0.5 for s3 in y3^2
pvar s3
dom3 = [0,1;-1,2;1,1.5];
int1 = @(f) int(f,s1,0,1);      int2 = @(f) int(f,s2,-1,2);     int3 = @(f) int(f,s3,1,1.5);
int123 = @(f) int3(int2(int1(f)));
z = polyopvar('z',{'s1','s2','s3'},dom3);
zv = 1 + s1*s2 - s3^2/2;
for p=1:3
    chk(maxdiff(apply_poly(int(z^p),{zv}),int123(zv^p))<tol,sprintf('12: int z^%d',p));
end
F = int([s1*s3*z^2-s2+1; s2*z]);
chk(maxdiff(apply_poly(F,{zv}),int123([s1*s3*zv^2-s2+1; s2*zv]))<tol,'12: weights, constants, vector');
chk(isequal(int(z^2,{'s3','s1','s2'},dom3([3,1,2],:)),int(z^2)),'12: variables in another order');
y1 = polyopvar('y1',{'s1','s2','s3'},dom3);
y2 = polyopvar('y2',{'s1','s3'},dom3([1,3],:));
y3 = polyopvar('y3',{'s2'},dom3(2,:));
yv = {zv, s1-s3+2, s2^2-1};
F = int([y1*y2; y2^2*y3; y3; y1+s2*y3]);
ref = int123([yv{1}*yv{2}; yv{2}^2*yv{3}; yv{3}; yv{1}+s2*yv{3}]);
chk(maxdiff(apply_poly(F,name_vals(F,{'y1','y2','y3'},yv)),ref)<tol,'12: rows on (s1,s2,s3), (s1,s3), s2');
chk(maxdiff(apply_poly(int(y3^2),yv(3)),int2(yv{3}^2))<tol,'12: y3^2 by default over s2 only');
chk(maxdiff(apply_poly(int(y3^2,[s1;s2;s3],dom3),yv(3)),int123(yv{3}^2))<tol,'12: y3^2 over all three: factor 0.5');
v3 = polyopvar({'y1';'y2';'y3'},{'s1','s2','s3'},dom3,[1 1 1; 1 0 1; 0 1 0]);
F = int([v3(1)*v3(2); v3(2)^2*v3(3); v3(3)]);
chk(maxdiff(apply_poly(F,name_vals(F,{'y1','y2','y3'},yv)),ref(1:3))<tol,'12: elements of a vector state');
% Tensor products: every copy of each variable integrated over
chk(maxdiff(apply_poly(int(otimes(z,z)),{zv}),int123(zv)^2)<tol,'12: otimes(z,z), 6 copies');
F = int(otimes(y1,y2));
chk(maxdiff(apply_poly(F,name_vals(F,{'y1','y2'},yv(1:2))),int123(yv{1})*int3(int1(yv{2})))<tol,'12: otimes(y1,y2), 2 copies of s1, s3');
F = int(otimes(v3(2),v3(3)));
chk(maxdiff(apply_poly(F,name_vals(F,{'y1','y2','y3'},yv)),int3(int1(yv{2}))*int2(yv{3}))<tol,'12: otimes of elements of a vector state');
% Functionals
G = z'*z - 1;
chk(isequal(int(G),G) && maxdiff(apply_poly(int(G,'t',[0,3]),{zv}),3*(int123(zv^2)-1))<tol,'12: functional, extra variable t: factor 3');
% A 3D PIE state: u = T*v, (T*v)(s) = int_0^s1 int_0^s2 int_0^s3 v
u3 = pde_var('state',1,[s1;s2;s3],[0,1;0,1;0,1]);
evalc('PIE3 = npie_struct(convert([diff(u3,t)==diff(u3,s1)+diff(u3,s2)+diff(u3,s3); subs(u3,s1,0)==0; subs(u3,s2,0)==0; subs(u3,s3,0)==0],''silent''));');
up3 = polyopvar(u3,PIE3,'pie');
vv = 1 + s1 - s2*s3;
uv = apply_poly(up3,{vv});
pvar t1 t2 t3
chk(maxdiff(uv,int(int(int(subs(vv,[s1;s2;s3],[t1;t2;t3]),t1,0,s1),t2,0,s2),t3,0,s3))<tol,'12: 3D PIE, T*v is the triple integral');
for p=[2,4]
    chk(maxdiff(apply_poly(int(up3^p),{vv}),int(int(int(uv^p,s1,0,1),s2,0,1),s3,0,1))<tol,sprintf('12: 3D PIE, int (T*v)^%d',p));
end
% In an SOS program: min gam s.t. gam + int(z^4) - 2*int(z^2) >= 0. The
% minimum of int(z^4 - 2z^2) is -1.5, the volume of the domain (z = 1)
for k=1:2
    if k==1
        F = int(z^4) - 2*int(z^2);
    else
        z_q = z.^2;     F = z_q'*z_q - 2*(z'*z);
    end
    prog = piesos_program(z,gam);
    prog = piesos_setobj(prog,gam);
    prog = piesos_ineq(prog,gam+F);
    evalc('prog_sol = piesos_solve(prog,sol_opts);');
    consts(k) = double(piesos_getsol(prog_sol,gam));
end
fprintf('  12: gam = %.6f with int(z^4), %.6f with z_q''*z_q; exact 1.5\n',consts(1),consts(2));
chk(all(abs(consts-1.5)<1e-4),'12: SOS bound gam = 1.5 with int(z^4) and with z_q''*z_q');

%% 13. Invalid inputs
chk_error(@() int(v(2),s1,[0,1]),'Partial integrals');
P2 = [v(1)^2; v(2)];
chk_error(@() int(P2,s1,[0,1]),'Partial integrals');
chk_error(@() int(u^2,s,[0,1]),'full domain');
chk_error(@() int(u^2,{'s','s'},[0,2;0,2]),'only once');
chk_error(@() int(u^2,s,[0,2,3]),'N x 2 array');
chk_error(@() int(u^2,{'s','t'}),'must be specified for variables');
chk_error(@() int(u^2,s^2,[0,2]),'pvar');
chk_error(@() int(u',s,[0,2]),'adjoint');

fprintf('Test_polyopvar_int: all cases passed.\n')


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
    error('Test_polyopvar_int:fail','FAILED: %s',msg);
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
        error('Test_polyopvar_int:fail','FAILED: wrong error "%s", expected "%s"',ME.message,expected);
    end
    fprintf('  passed: error "%s"\n',expected);
    return
end
error('Test_polyopvar_int:fail','FAILED: no error, expected "%s"',expected);
end
