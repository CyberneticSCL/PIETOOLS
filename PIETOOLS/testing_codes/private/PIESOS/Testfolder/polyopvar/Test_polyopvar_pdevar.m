% Test_polyopvar_pdevar.m -- verify X = polyopvar(u) for a PDE state u
% declared with pde_var (through pdevar2polyopvar): the fields of X, the
% map X(u) = u evaluated on test values (apply_poly), distinct names for
% distinct states, the call without output, invalid inputs, the use of X
% in place of the PDE state of a PIE, subs(F(X),X,PIE.T*x),
% X = polyopvar(u,PIE), named as the PIE names u, in Liediff, and
% X = polyopvar(u,PIE,'pie'), u in terms of the PIE state.
% Cases 10-20: X = polyopvar(U,PIE,'pie') for a state U or a stack
% [U1;U2;...] of states, vector-valued states, states on different
% variables and ODE states, Dirichlet, Neumann, Robin, periodic and
% fourth-order BCs, second-order time derivatives, delays, inputs, one
% and two spatial variables, variables merged by convert, linear
% (pie_struct) and nonlinear PIEs, and in an SOS program; and the naming
% form polyopvar(U,PIE) on the variables of the PIE where convert merges
% or rescales them (delays), with the Lie derivative along the PIE.
%
% Expected fields are written out from the class documentation
% (@polyopvar/polyopvar.m) and the inputs of pde_var; values are checked
% against the definition of each map, not against another routine that
% shares its indexing: u in terms of the PIE state x satisfies the BCs,
% and its derivatives defining the PIE state equal x (e.g. U_ss = x for
% Dirichlet BCs), and it does not depend on components that do not
% determine U (e.g. U_t for a wave equation). Which PIE component belongs
% to which state is read from PIE.pde2pie.x (idx, tdiff, delay), depmat.

% DJ (CC), 12/01/2026: Initial coding;
% DJ (CC), 12/02/2026: Case 9, polyopvar(u,PIE,'pie'); case 6, a stack
%                        [u;u2] is now accepted; case 7 passes the value
%                        of x by name, as the result failed for IDs of y
%                        whose name x<ID> sorts before that of x (e.g.
%                        10-19, after other tests in the session);
% DJ (CC), 12/02/2026: Cases 10-20 and their helpers from the test
%                        Test_polyopvar_pdevar_pie.m (cases 1-11, deleted:
%                        one test per function); chk_error takes the
%                        expected message as an option; tol 1e-9, as
%                        there;
% DJ (CC), 12/05/2026: Cases 14, 20 evaluate dV at the zero history
%                        directly (apply_poly accepts values constant in a
%                        variable of their state since 12/03), no longer as
%                        the mean at h and -h; case 14 also at history s1;

% tol = 1e-10;                                                              % DJ (CC), 12/02/2026 (was)
tol = 1e-9;                                                                 % DJ (CC), 12/02/2026
pvar s1 s2 t

%% 1. Scalar state on [0,2]
u = pde_var(s1,[0,2]);
U = polyopvar(u);
uname = sprintf('x%d',u.x{1}.ID);
chk(isa(U,'polyopvar') && isequal(U.varname,{uname}),'1: varname x<ID>');
chk(isequal(U.dims.in,1) && isequal(U.dims.out,1) && isequal(U.matdim,[1,1]),'1: dims');
chk(isequal(U.vars.in,{'s1'}) && isequal(U.vars.out,{'s1'}),'1: vars');
chk(isequal(U.dom.in,[0,2]) && isequal(U.dom.out,[0,2]),'1: dom');
chk(isequal(logical(U.depmat.in),true),'1: depmat');
chk(isequal(U,polyopvar(uname,1,s1,[0,2])),'1: same as declaration by name');
chk(isequal(U,pdevar2polyopvar(u)),'1: same as pdevar2polyopvar');
uval = 1 + 2*s1 - s1^3;
chk(maxdiff(apply_poly(U,{uval}),uval)<tol,'1: U(u) = u');

%% 2. Vector state on two variables, declared in unsorted order
v = pde_var('state',3,[s2;s1],[-1,1;0,1]);
V = polyopvar(v);
chk(isequal(V.varname,{sprintf('x%d',v.x{1}.ID)}),'2: varname');
chk(isequal(V.dims.in,3) && isequal(V.matdim,[3,1]),'2: dims');
chk(isequal(V.vars.in,{'s1','s2'}) && isequal(V.dom.in,[0,1;-1,1]),'2: vars, dom sorted');
chk(isequal(logical(V.depmat.in),[true,true]),'2: depmat');
vval = [s1; s2^2; s1*s2-1];
chk(maxdiff(apply_poly(V,{vval}),vval)<tol,'2: V(v) = v');

%% 3. ODE state
w = pde_var(2);
W = polyopvar(w);
chk(isequal(W.dims.in,2) && isempty(W.vars.in) && isequal(W.matdim,[2,1]),'3: ODE state');
chk(maxdiff(apply_poly(W,{[3;-1]}),[3;-1])<tol,'3: W(w) = w');

%% 4. Distinct states stay distinct; the same state twice is one state
u2 = pde_var(s2,[0,1]);
P = [polyopvar(u);polyopvar(u2)];
names = {uname; sprintf('x%d',u2.x{1}.ID)};
[names_sorted,idcs] = sort(names);      % P.varname is sorted
chk(isequal(P.varname,names_sorted),'4: two states');
depmat_decl = logical([1 0; 0 1]);     % rows u(s1), u2(s2); columns s1, s2
chk(isequal(logical(P.depmat.in),depmat_decl(idcs,:)),'4: depmat.in');
u2val = 2 - s2;
xvals = {uval; u2val};
chk(maxdiff(apply_poly(P,xvals(idcs)),[uval;u2val])<tol,'4: P(u,u2) = [u;u2]');
Q = polyopvar(u) + polyopvar(u);
chk(isequal(Q.varname,{uname}),'4: same state twice, one state');
chk(maxdiff(apply_poly(Q,{uval}),2*uval)<tol,'4: U+U = 2u');

%% 5. Without output, the state is returned as ans
clear ans
polyopvar(u);
chk(exist('ans','var')==1 && isequal(ans,U),'5: without output');         %#ok<NOANS>

%% 6. Invalid inputs: not a single state variable
chk_error(@() polyopvar(2*u),'6: multiple of a state');
chk_error(@() polyopvar(diff(u,s1)),'6: derivative of a state');
% chk_error(@() polyopvar([u;u2]),'6: two states');                         % DJ (CC), 12/02/2026 (was)
% A stack of states: the stack of the states (case 10)
chk(isequal(polyopvar([u;u2]),[polyopvar(u);polyopvar(u2)]),'6: two states');   % DJ (CC), 12/02/2026
chk_error(@() polyopvar(pde_var('input',1,s1,[0,1])),'6: input');
chk_error(@() polyopvar(diff(u,t)==diff(u,s1,2)),'6: equation');

%% 7. In place of the PDE state of a PIE: subs(F(Y),Y,PIE.T*x)
% Burgers' equation; PIE state x = y_ss, y = T*x with y(0) = y(1) = 0
y = pde_var(s1,[0,1]);
PDE = [diff(y,t)==diff(y,s1,2)-y*diff(y,s1);
       subs(y,s1,0)==0;
       subs(y,s1,1)==0];
PIE = convert(PDE,'silent');
x = PIE.x;
Y = polyopvar(y);
xval = 1 - 3*s1 + s1^2;
yval = apply_poly(PIE.T*x,{xval});
% yval by its definition: y_ss = x, y(0) = y(1) = 0
chk(maxdiff(diff(diff(yval,s1),s1),xval)<tol && ...
    maxdiff(subs(yval,s1,0),0)<tol && maxdiff(subs(yval,s1,1),0)<tol,'7: y = T*x');
% Pointwise square and energy int_0^1 y^2 ds, in terms of x
F = subs(Y.^2,Y,PIE.T*x);
% subs keeps Y in F.varname, unused, and apply_poly takes the values in
% the order of F.varname: pass xval at the position of x (by position,
% the test failed when the name x<ID> of Y sorted before that of x)
xvals_F = cell(numel(F.varname),1);                                         % DJ (CC), 12/02/2026
xvals_F(strcmp(F.varname,x.varname{1})) = {xval};                           % DJ (CC), 12/02/2026
% chk(maxdiff(apply_poly(F,{xval}),yval^2)<tol,'7: F(T*x) = (T*x)^2');      % DJ (CC), 12/02/2026 (was)
chk(maxdiff(apply_poly(F,xvals_F),yval^2)<tol,'7: F(T*x) = (T*x)^2');       % DJ (CC), 12/02/2026
E = subs(Y'*Y,Y,PIE.T*x);
xvals_E = cell(numel(E.varname),1);                                         % DJ (CC), 12/02/2026
xvals_E(strcmp(E.varname,x.varname{1})) = {xval};                           % DJ (CC), 12/02/2026
% chk(maxdiff(apply_poly(E,{xval}),int(yval^2,s1,0,1))<tol,'7: E(T*x) = int (T*x)^2');   % DJ (CC), 12/02/2026 (was)
chk(maxdiff(apply_poly(E,xvals_E),int(yval^2,s1,0,1))<tol,'7: E(T*x) = int (T*x)^2');   % DJ (CC), 12/02/2026

%% 8. polyopvar(u,PIE): named as the PIE names the PDE state, for Liediff
% One state: the PIE calls it x1, whatever its ID
YP = polyopvar(y,PIE);
chk(isequal(YP.varname,{'x1'}) && isequal(PIE.space_pde.x.varname,{'x1'}),'8: name x1 in the PIE');
chk(isequal(YP.vars,Y.vars) && isequal(YP.dom,Y.dom) && isequal(YP.dims,Y.dims),'8: same space as polyopvar(y)');
chk(isequal(YP,pdevar2polyopvar(y,PIE)),'8: same as pdevar2polyopvar');
% d/dt int y^2 = 2 int y (y_ss - y y_s), with y_ss = x
dV = Liediff(YP'*YP,PIE);
dV_val = 2*int(yval*(xval - yval*diff(yval,s1)),s1,0,1);
chk(maxdiff(apply_poly(dV,{xval}),dV_val)<tol,'8: Liediff, one state');
if y.x{1}.ID~=1
    % Named after its ID, the state is not one of the PIE
    chk_error(@() Liediff(Y'*Y,PIE),'8: Liediff with x<ID>');
end
% Two states, declared as w, v, in the PDE in the order v, w
w2 = pde_var(s1,[0,1]);
v2 = pde_var(s1,[0,1]);
PDE2 = [diff(v2,t)==diff(v2,s1,2)+w2*v2;
        diff(w2,t)==diff(w2,s1,2)-v2;
        subs(v2,s1,0)==0;   subs(v2,s1,1)==0;
        subs(w2,s1,0)==0;   subs(w2,s1,1)==0];
PIE2 = convert(PDE2,'silent');
Vp = polyopvar(v2,PIE2);
Wp = polyopvar(w2,PIE2);
% The PDE states of the PIE are named x1, x2 in the order of their IDs
chk(isequal(Wp.varname,{'x1'}) && isequal(Vp.varname,{'x2'}),'8: names x1, x2 by ID');
% Values of the PIE states x (x_k = u_ss for its PDE state u), and of
% the PDE states u = T*x; row k of T is the PDE state with the ID
% space_pde.x.ID(pde2pie.x.idx(k,1)), the PIE state of the k-th name
x2 = PIE2.x;
xvals2 = {1 - 2*s1 + s1^2; s1 - 3*s1^3};      % ordered as x2.varname
uvals2 = apply_poly(PIE2.T*x2,xvals2);
IDs_rows = PIE2.space_pde.x.ID(PIE2.pde2pie.x.idx(:,1));
vval2 = uvals2(IDs_rows==v2.x{1}.ID);
wval2 = uvals2(IDs_rows==w2.x{1}.ID);
chk(maxdiff(diff(diff(vval2,s1),s1),xvals2{IDs_rows==v2.x{1}.ID})<tol,'8: v = T*x');
% d/dt int v^2 = 2 int v (v_ss + w v): wrong if v and w were swapped
dV2 = Liediff(Vp'*Vp,PIE2);
[~,loc] = ismember(dV2.varname,x2.varname);
dV2_val = 2*int(vval2*(diff(diff(vval2,s1),s1) + wval2*vval2),s1,0,1);
chk(maxdiff(apply_poly(dV2,xvals2(loc)),dV2_val)<tol,'8: Liediff, two states');
% A state that is not in the PIE, and a PIE that is not a PIE
chk_error(@() polyopvar(u,PIE),'8: state not in the PIE');
chk_error(@() polyopvar(y,struct('x',1)),'8: not a PIE');

%% 9. polyopvar(u,PIE,'pie'): u in terms of the PIE state
% Burgers (case 7): y_ss = x, y(0) = y(1) = 0, so Y'*Y = int y^2
YT = polyopvar(y,PIE,'pie');
chk(isequal(YT.varname,x.varname) && isequal(size(YT),[1,1]),'9: Burgers, in the PIE state');
yT_val = apply_poly(YT,{xval});
chk(maxdiff(diff(diff(yT_val,s1),s1),xval)<tol && maxdiff(subs(yT_val,s1,0),0)<tol && ...
    maxdiff(subs(yT_val,s1,1),0)<tol,'9: Burgers, y = T_pde*x');
chk(maxdiff(apply_poly(YT'*YT,{xval}),int(yT_val^2,s1,0,1))<tol,'9: Burgers, int y^2');
chk(isequal(polyopvar(y,PIE,"pie"),YT) && isequal(pdevar2polyopvar(y,PIE,'pie'),YT),'9: string, pdevar2polyopvar');
chk_error(@() polyopvar(y,PIE,'pde'),'9: third input not pie');

% A linear PDE (pie_struct): a vector state v, a state w with an input
% in a BC, an ODE state z
v3 = pde_var('state',2,s1,[0,1]);
w3 = pde_var(s1,[0,1]);
z3 = pde_var(1);
d3 = pde_var('input',1);
PDE3 = [diff(v3,t)==diff(v3,s1,2);
        diff(w3,t)==diff(w3,s1,2)+[1,0]*v3;
        diff(z3,t)==-z3+int(w3,s1,0,1);
        subs(v3,s1,0)==0;   subs(v3,s1,1)==0;
        subs(w3,s1,0)==0;   subs(diff(w3,s1),s1,1)==d3];
PIE3 = convert(PDE3,'silent');
chk(isa(PIE3,'pie_struct'),'9: linear PDE gives a pie_struct');
PIE3n = npie_struct(PIE3);              % names the PDE and PIE states
x3 = PIE3n.x;
% Values of the PIE components, by the ID of their PDE state: x_v = v_ss,
% x_w = w_ss, x_z = z; ordered as x3.varname
IDs3 = PIE3n.space_pde.x.ID(PIE3n.pde2pie.x.idx(:,1));
xv_v = [1-2*s1; s1^2];      xv_w = 3*s1-1;      xv_z = 2.5;
xvals3 = cell(numel(IDs3),1);
xvals3{IDs3==v3.x{1}.ID} = xv_v;
xvals3{IDs3==w3.x{1}.ID} = xv_w;
xvals3{IDs3==z3.x{1}.ID} = xv_z;
[~,loc] = ismember(x3.varname,PIE3n.space.x.varname);
xvals3 = xvals3(loc);
VT = polyopvar(v3,PIE3,'pie');
chk(isequal(VT.varname,x3.varname) && isequal(size(VT),[2,1]),'9: vector state, in the PIE state');
vT_val = apply_poly(VT,xvals3);
chk(maxdiff(diff(diff(vT_val,s1),s1),xv_v)<tol && maxdiff(subs(vT_val,s1,0),[0;0])<tol && ...
    maxdiff(subs(vT_val,s1,1),[0;0])<tol,'9: vector state, v = T_pde*x');
ZT = polyopvar(z3,PIE3,'pie');
chk(maxdiff(apply_poly(ZT,xvals3),xv_z)<tol,'9: ODE state, z = x_z');
% x_pde = T_pde*x + Tw_pde*w: w is not a function of x alone
chk_error(@() polyopvar(w3,PIE3,'pie'),'9: input in a BC');
% The name in a pie_struct, as in its npie_struct
names3 = PIE3n.space_pde.x.varname;
chk(isequal(polyopvar(w3,PIE3).varname,names3(PIE3n.space_pde.x.ID==w3.x{1}.ID)),'9: name in a pie_struct');

% Wave equation: PIE components q_ss and q_t, two rows of PIE.T, one row
% of T_pde, independent of q_t
q = pde_var(s1,[0,1]);
PIEw = npie_struct(convert([diff(q,t,2)==diff(q,s1,2); subs(q,s1,0)==0; subs(q,s1,1)==0],'silent'));
chk(size(PIEw.T,1)==2 && numel(PIEw.space.x.dims)==2,'9: wave, two PIE components');
QT = polyopvar(q,PIEw,'pie');
chk(isequal(size(QT),[1,1]),'9: wave, one row');
tdiffs = PIEw.pde2pie.x.tdiff;
xw_a = cell(2,1);
xw_a{tdiffs==0} = 1-3*s1+s1^2;
xw_a{tdiffs==1} = 2*s1;
xw_b = xw_a;
xw_b{tdiffs==1} = s1^2-4;
[~,loc] = ismember(QT.varname,PIEw.space.x.varname);
qa_val = apply_poly(QT,xw_a(loc));
qb_val = apply_poly(QT,xw_b(loc));
chk(maxdiff(diff(diff(qa_val,s1),s1),xw_a{tdiffs==0})<tol && maxdiff(subs(qa_val,s1,0),0)<tol && ...
    maxdiff(subs(qa_val,s1,1),0)<tol && maxdiff(qa_val,qb_val)<tol,'9: wave, q = T_pde*x');

% Two spatial variables: heat equation, u = 0 on the boundary
r2 = pde_var('state',1,[s1;s2],[0,1;0,1]);
PDE2D = [diff(r2,t)==diff(r2,s1,2)+diff(r2,s2,2);
         subs(r2,s1,0)==0;  subs(r2,s1,1)==0;
         subs(r2,s2,0)==0;  subs(r2,s2,1)==0];
PIE2D = npie_struct(convert(PDE2D,'silent'));
R2 = polyopvar(r2,PIE2D,'pie');
% Values of the components: the one on both variables is u_s1s1s2s2
is_main = all(PIE2D.space.x.depmat,2);
chk(nnz(is_main)==1,'9: 2D, one component on both variables');
xvals2D = cell(numel(is_main),1);
xvals2D(:) = {0};
xvals2D{is_main} = 1 + s1*s2 - 2*s2^2;
[~,loc] = ismember(R2.varname,PIE2D.space.x.varname);
r2_val = apply_poly(R2,xvals2D(loc));
chk(maxdiff(diff(diff(diff(diff(r2_val,s1),s1),s2),s2),xvals2D{is_main})<tol,'9: 2D, u_s1s1s2s2 = x');
chk(maxdiff(subs(r2_val,s1,0),0)<tol && maxdiff(subs(r2_val,s1,1),0)<tol && ...
    maxdiff(subs(r2_val,s2,0),0)<tol && maxdiff(subs(r2_val,s2,1),0)<tol,'9: 2D, u = 0 on the boundary');

%% 10. Vector state (3x1) and a scalar state, nonlinear PDE (npie_struct)
% u(0)=0, u_s(1)=0 (each row): x_u = u_ss; q(0)=q(1)=0: x_q = q_ss
u = pde_var('state',3,s1,[0,1]);
q = pde_var(s1,[0,1]);
PDE = [diff(u,t)==diff(u,s1,2)+[0;1;0]*([1,0,0]*u);
       diff(q,t)==diff(q,s1,2)-q*([1,0,0]*u);
       subs(u,s1,0)==0;   subs(diff(u,s1),s1,1)==0;
       subs(q,s1,0)==0;   subs(q,s1,1)==0];
PIE = convert(PDE,'silent');
chk(isa(PIE,'npie_struct'),'10: nonlinear PDE gives an npie_struct');
vals = zero_vals(PIE);
xu = [1-2*s1; s1^2; 3*s1-1];    xq = 2-s1^3;
vals{main_comp(PIE,u)} = xu;
vals{main_comp(PIE,q)} = xq;
U = no_warning(@() polyopvar(u,PIE,'pie'),'10: u');
Q = no_warning(@() polyopvar(q,PIE,'pie'),'10: q');
chk(isequal(size(U),[3,1]) && isequal(size(Q),[1,1]),'10: sizes');
chk(isequal(U.varname,PIE.x.varname),'10: in the PIE states');
uval = eval_pie(U,PIE,vals);
qval = eval_pie(Q,PIE,vals);
chk(maxdiff(diff(uval,s1,2),xu)<tol && maxdiff(subs(uval,s1,0),zeros(3,1))<tol && ...
    maxdiff(subs(diff(uval,s1),s1,1),zeros(3,1))<tol,'10: u = T_pde*x (u_ss = x_u, u(0)=0, u_s(1)=0)');
chk(maxdiff(diff(qval,s1,2),xq)<tol && maxdiff(subs(qval,s1,0),0)<tol && maxdiff(subs(qval,s1,1),0)<tol,'10: q = T_pde*x');
% Stacks, in any order, with repetition: rows of the separate results
chk(maxdiff(eval_pie(polyopvar([u;q],PIE,'pie'),PIE,vals),[uval;qval])<tol,'10: [u;q]');
chk(maxdiff(eval_pie(polyopvar([q;u],PIE,'pie'),PIE,vals),[qval;uval])<tol,'10: [q;u]');
chk(maxdiff(eval_pie(polyopvar([q;u;q],PIE,'pie'),PIE,vals),[qval;uval;qval])<tol,'10: [q;u;q]');
chk(maxdiff(eval_pie(polyopvar([u;u],PIE,'pie'),PIE,vals),[uval;uval])<tol,'10: [u;u]');
chk(isequal(size(polyopvar([q;u;q],PIE,'pie')),[5,1]),'10: size of [q;u;q]');
% Rows of PIE.x_pde (the same map), ordered as space_pde.x
idx_u = find(PIE.space_pde.x.ID==u.x{1}.ID);
xrow0 = cumsum([0;PIE.space_pde.x.dims(:)]);
xpde_val = eval_pie(PIE.x_pde,PIE,vals);
chk(maxdiff(xpde_val(xrow0(idx_u)+1:xrow0(idx_u+1)),uval)<tol,'10: rows of PIE.x_pde');
% The naming forms of the stack: the stacked names
chk(isequal(polyopvar([u;q]),[polyopvar(u);polyopvar(q)]),'10: polyopvar([u;q])');
chk(isequal(polyopvar([q;u],PIE),[polyopvar(q,PIE);polyopvar(u,PIE)]),'10: polyopvar([q;u],PIE)');
chk(isequal(pdevar2polyopvar([u;q],PIE,'pie'),polyopvar([u;q],PIE,'pie')),'10: pdevar2polyopvar of a stack');
% The functional int u'*u in the PIE state
chk(maxdiff(eval_pie(U'*U,PIE,vals),int(uval.'*uval,s1,0,1))<tol,'10: U''*U = int u''*u');
% String, upper case
chk(isequal(polyopvar(q,PIE,"PIE"),Q),'10: "PIE"');

%% 11. States on different variables (s1 on [0,1], s2 on [0,2]) and a 2x1
%% ODE state, linear PDE (pie_struct)
ua = pde_var(s1,[0,1]);
ub = pde_var(s2,[0,2]);
z = pde_var(2);
PDE = [diff(ua,t)==diff(ua,s1,2)+int(ub,s2,0,2);
       diff(ub,t)==diff(ub,s2,2)+[1,0]*z;
       diff(z,t)==[-1,0;0,-2]*z+[1;0]*int(ua,s1,0,1);
       subs(ua,s1,0)==0;  subs(ua,s1,1)==0;
       subs(ub,s2,0)==0;  subs(diff(ub,s2),s2,2)==0];
PIE = convert(PDE,'silent');
chk(isa(PIE,'pie_struct'),'11: linear PDE gives a pie_struct');
PIEn = npie_struct(PIE);            % the component data; names as in the call
chk(isequal(PIEn.space.dom,[0,1;0,2]),'11: variables not rescaled');
vals = zero_vals(PIEn);
xa = 1-4*s1^2;      xb = s2-1;      xz = [0.5;-3];
vals{main_comp(PIEn,ua)} = xa;
vals{main_comp(PIEn,ub)} = xb;
vals{main_comp(PIEn,z)} = xz;
Ua = no_warning(@() polyopvar(ua,PIE,'pie'),'11: ua');
Ub = no_warning(@() polyopvar(ub,PIE,'pie'),'11: ub');
Z = no_warning(@() polyopvar(z,PIE,'pie'),'11: z');
chk(isequal(Ua.vars.out,{'s1'}) && isequal(Ub.vars.out,{'s2'}) && isempty(Z.vars.out),'11: output variables');
aval = eval_pie(Ua,PIEn,vals);
bval = eval_pie(Ub,PIEn,vals);
zval = eval_pie(Z,PIEn,vals);
chk(maxdiff(diff(aval,s1,2),xa)<tol && maxdiff(subs(aval,s1,0),0)<tol && maxdiff(subs(aval,s1,1),0)<tol,'11: ua = T_pde*x');
chk(maxdiff(diff(bval,s2,2),xb)<tol && maxdiff(subs(bval,s2,0),0)<tol && ...
    maxdiff(subs(diff(bval,s2),s2,2),0)<tol,'11: ub = T_pde*x (on [0,2])');
chk(maxdiff(zval,xz)<tol,'11: z = x_z');
chk(maxdiff(eval_pie(polyopvar([z;ub;ua],PIE,'pie'),PIEn,vals),[zval;bval;aval])<tol,'11: [z;ub;ua]');
chk(maxdiff(eval_pie(Ub'*Ub,PIEn,vals),int(bval^2,s2,0,2))<tol,'11: int ub^2 over [0,2]');
chk(maxdiff(eval_pie(Z'*Z+Ua'*Ua,PIEn,vals),xz.'*xz+int(aval^2,s1,0,1))<tol,'11: z''*z + int ua^2');
% The naming form: the states' own variables, no warning
Y = no_warning(@() polyopvar([ua;ub;z],PIE),'11: naming form');
chk(isequal(Y.vars.in(:),{'s1';'s2'}) && isequal(Y.dom.in,[0,1;0,2]),'11: naming form on the own variables');

%% 12. BCs: Neumann and periodic (an auxiliary constant component),
%% Robin on [-1,2], fourth order
% Neumann: u_ss = x_main (zero mean), u_s(0)=u_s(1)=0; the constant
% component shifts u by a constant
un = pde_var(s1,[0,1]);
PIE = npie_struct(convert([diff(un,t)==diff(un,s1,2); subs(diff(un,s1),s1,0)==0; subs(diff(un,s1),s1,1)==0],'silent'));
check_aux(PIE,un,1-6*s1+6*s1^2,@(v) [subs(diff(v,s1),s1,0); subs(diff(v,s1),s1,1)],tol,'12: Neumann');
% Periodic: u(0)=u(1), u_s(0)=u_s(1)
up = pde_var(s1,[0,1]);
PIE = npie_struct(convert([diff(up,t)==diff(up,s1,2); subs(up,s1,0)==subs(up,s1,1);
                           subs(diff(up,s1),s1,0)==subs(diff(up,s1),s1,1)],'silent'));
check_aux(PIE,up,1-6*s1+6*s1^2,@(v) [subs(v,s1,0)-subs(v,s1,1); subs(diff(v,s1),s1,0)-subs(diff(v,s1),s1,1)],tol,'12: periodic');
% Robin on [-1,2]: u_s(-1) = u(-1), u(2) = 0
ur = pde_var(s1,[-1,2]);
PIE = convert([diff(ur,t)==diff(ur,s1,2); subs(diff(ur,s1),s1,-1)==subs(ur,s1,-1); subs(ur,s1,2)==0],'silent');
X = no_warning(@() polyopvar(ur,PIE,'pie'),'12: Robin');
PIEn = npie_struct(PIE);
vals = zero_vals(PIEn);
xr = 2+s1-s1^2;
vals{main_comp(PIEn,ur)} = xr;
rval = eval_pie(X,PIEn,vals);
chk(maxdiff(diff(rval,s1,2),xr)<tol && maxdiff(subs(diff(rval,s1),s1,-1)-subs(rval,s1,-1),0)<tol && ...
    maxdiff(subs(rval,s1,2),0)<tol,'12: Robin, u = T_pde*x');
% Fourth order, clamped: u = u_s = 0 at 0 and 1, u_ssss = x
u4 = pde_var(s1,[0,1]);
PIE = convert([diff(u4,t)==-diff(u4,s1,4); subs(u4,s1,0)==0; subs(diff(u4,s1),s1,0)==0;
               subs(u4,s1,1)==0; subs(diff(u4,s1),s1,1)==0],'silent');
X = no_warning(@() polyopvar(u4,PIE,'pie'),'12: fourth order');
PIEn = npie_struct(PIE);
vals = zero_vals(PIEn);
x4 = 1-s1+3*s1^2;
vals{main_comp(PIEn,u4)} = x4;
val4 = eval_pie(X,PIEn,vals);
chk(maxdiff(diff(val4,s1,4),x4)<tol && maxdiff([subs(val4,s1,0);subs(diff(val4,s1),s1,0);subs(val4,s1,1);subs(diff(val4,s1),s1,1)],zeros(4,1))<tol, ...
    '12: fourth order, u = T_pde*x');

%% 13. Second-order time derivative: 2x1 wave equation, components u_ss
%% (tdiff 0) and (u_t)_ss (tdiff 1); u does not depend on u_t
uw = pde_var('state',2,s1,[0,1]);
PIE = npie_struct(convert([diff(uw,t,2)==diff(uw,s1,2); subs(uw,s1,0)==0; subs(uw,s1,1)==0],'silent'));
comps = state_comps(PIE,uw);
chk(numel(comps)==2 && size(PIE.T,1)==4,'13: two PIE components, four rows of PIE.T');
X = no_warning(@() polyopvar(uw,PIE,'pie'),'13: wave');
chk(isequal(size(X),[2,1]),'13: two rows');
k0 = comps(PIE.pde2pie.x.tdiff(comps)==0);
k1 = comps(PIE.pde2pie.x.tdiff(comps)==1);
vals_a = zero_vals(PIE);
vals_a{k0} = [1-3*s1+s1^2; s1];
vals_a{k1} = [2*s1; 1];
vals_b = vals_a;
vals_b{k1} = [s1^2-4; 5*s1];
wa = eval_pie(X,PIE,vals_a);
wb = eval_pie(X,PIE,vals_b);
chk(maxdiff(diff(wa,s1,2),vals_a{k0})<tol && maxdiff(subs(wa,s1,0),[0;0])<tol && ...
    maxdiff(subs(wa,s1,1),[0;0])<tol,'13: u = T_pde*x');
chk(maxdiff(wa,wb)<tol,'13: independent of u_t');

%% 14. Delay: convert rescales s1 to [-1,1] (and adds the history as a
%% state on [-1,1]^2): the result is u in the PIE's variable, with a warning
ud = pde_var(s1,[0,1]);
evalc('PIE = npie_struct(convert([diff(ud,t)==diff(ud,s1,2)-0.5*subs(ud,t,t-1); subs(ud,s1,0)==0; subs(ud,s1,1)==0],''silent''));');
comps = state_comps(PIE,ud);
kmain = comps(PIE.pde2pie.x.delay(comps)==0 & PIE.pde2pie.x.tdiff(comps)==0);
khist = setdiff(comps,kmain);
chk(isscalar(kmain) && isscalar(khist),'14: a main and a history component');
lastwarn('');
X = polyopvar(ud,PIE,'pie');
[~,wid] = lastwarn;
chk(strcmp(wid,'pdevar2polyopvar:rescaledVars'),'14: warning for rescaled variables');
chk(isequal(X.vars.out,{'s1'}) && isequal(X.dom.out,[-1,1]),'14: in the PIE''s variable on [-1,1]');
vals_a = zero_vals(PIE);
vals_a{kmain} = 1-3*s1+s1^2;
vals_b = vals_a;
vals_b{khist} = s1*s2-2*s2^2;
da = eval_pie(X,PIE,vals_a);
db = eval_pie(X,PIE,vals_b);
chk(maxdiff(subs(da,s1,-1),0)<tol && maxdiff(subs(da,s1,1),0)<tol,'14: BCs at the rescaled boundary');
chk(maxdiff(diff(da,s1,2),vals_a{kmain})<tol,'14: u_ss = x in the rescaled variable');
chk(maxdiff(da,db)<tol,'14: independent of the history');
% The naming form polyopvar(ud,PIE) is also on the PIE's variable, with the
% warning, so that Liediff accepts functionals of it
lastwarn('');
Y = polyopvar(ud,PIE);
[~,wid] = lastwarn;
chk(strcmp(wid,'pdevar2polyopvar:rescaledVars'),'14: warning, naming form');
chk(isequal(Y.vars.in,{'s1'}) && isequal(Y.dom.in,[-1,1]),'14: naming form on [-1,1]');
chk(isequal(Y.varname,PIE.space_pde.x.varname(PIE.space_pde.x.ID==ud.x{1}.ID)),'14: name of the PIE');
chk(maxdiff(apply_poly(Y'*Y,{da}),int(da^2,s1,-1,1))<tol,'14: Y''*Y = int u^2 over [-1,1]');
% For s in [0,1] rescaled to r = 2s-1 in [-1,1], u_t = 4u_rr - 0.5u(t-1).
% With the history component zero, the delayed state equals u, so that
% d/dt int u^2 dr = 2 int u*(4u_rr-0.5u) dr, with u_rr = x.
% DJ (CC), 12/05/2026: start (dV at the zero history directly)
% The history is a state on (s1,s2); its values 0 and s1 are constant in
% s2, which apply_poly accepts since its copies of s2 follow the state's
% variables, not the value. dV is affine in the history (u does not
% depend on it), so with h depending on s2: dV(h) + dV(-h) = 2*dV(0), and
% dV(s1+h) + dV(0) = dV(s1) + dV(h)
dV = Liediff(Y'*Y,PIE);
dV0 = eval_pie(dV,PIE,vals_a);
chk(maxdiff(dV0,2*int(da*(4*vals_a{kmain}-0.5*da),s1,-1,1))<tol,'14: Liediff of int u^2');
vals_c = vals_a;
vals_c{khist} = -vals_b{khist};
dVb = eval_pie(dV,PIE,vals_b);
chk(maxdiff(dVb+eval_pie(dV,PIE,vals_c),2*dV0)<tol,'14: dV affine in the history');
vals_d = vals_a;
vals_d{khist} = s1;
vals_e = vals_a;
vals_e{khist} = s1+vals_b{khist};
chk(maxdiff(eval_pie(dV,PIE,vals_e)+dV0,eval_pie(dV,PIE,vals_d)+dVb)<tol,'14: history s1, constant in s2');
% DJ (CC), 12/05/2026: end

%% 15. Inputs: a disturbance in the equation of ua (not in T_pde), a control
%% in a BC of ub (Tu_pde nonzero in its row: ub is not a function of x)
ua = pde_var(s1,[0,1]);
ub = pde_var(s1,[0,1]);
w = pde_var('input',1);
c = pde_var('control',1);
PIE = convert([diff(ua,t)==diff(ua,s1,2)+w; diff(ub,t)==diff(ub,s1,2)+ua;
               subs(ua,s1,0)==0; subs(ua,s1,1)==0; subs(ub,s1,0)==0; subs(ub,s1,1)==c],'silent');
PIEn = npie_struct(PIE);
chk(size(PIEn.pie2pde.Tu,1)>0,'15: Tu_pde set');
Ua = no_warning(@() polyopvar(ua,PIE,'pie'),'15: ua');
vals = zero_vals(PIEn);
xa = 1+s1;
vals{main_comp(PIEn,ua)} = xa;
aval = eval_pie(Ua,PIEn,vals);
chk(maxdiff(diff(aval,s1,2),xa)<tol && maxdiff(subs(aval,s1,0),0)<tol && maxdiff(subs(aval,s1,1),0)<tol,'15: ua = T_pde*x');
chk(isequal(size(polyopvar([ua;ua],PIE,'pie')),[2,1]),'15: [ua;ua]');
chk_error(@() polyopvar(ub,PIE,'pie'),'inputs of the PIE','15: control in a BC of ub');
chk_error(@() polyopvar([ua;ub],PIE,'pie'),'inputs of the PIE','15: stack with ub');
chk(isequal(polyopvar([ua;ub],PIE).varname,polyopvar([ub;ua],PIE).varname),'15: naming of the stack still works');

%% 16. Two spatial variables: a 2x1 state with u = 0 on the boundary, and a
%% scalar state with u(0,s2) = 0, u_s1(1,s2) = 0, u(s1,0) = u(s1,1) = 0
u2 = pde_var('state',2,[s1;s2],[0,1;0,1]);
PIE = convert([diff(u2,t)==diff(u2,s1,2)+diff(u2,s2,2); subs(u2,s1,0)==0; subs(u2,s1,1)==0;
               subs(u2,s2,0)==0; subs(u2,s2,1)==0],'silent');
X = no_warning(@() polyopvar(u2,PIE,'pie'),'16: 2D vector');
PIEn = npie_struct(PIE);
vals = zero_vals(PIEn);
x2 = [1+s1*s2-2*s2^2; s1-s2];
vals{main_comp(PIEn,u2)} = x2;
val2 = eval_pie(X,PIEn,vals);
chk(maxdiff(diff(diff(val2,s1,2),s2,2),x2)<tol,'16: u_s1s1s2s2 = x (2x1)');
chk(maxdiff([subs(val2,s1,0);subs(val2,s1,1);subs(val2,s2,0);subs(val2,s2,1)],zeros(8,1))<tol,'16: u = 0 on the boundary (2x1)');
chk(maxdiff(eval_pie(X'*X,PIEn,vals),int(int(val2.'*val2,s1,0,1),s2,0,1))<tol,'16: int int u''*u');
um = pde_var('state',1,[s1;s2],[0,1;0,1]);
PIE = convert([diff(um,t)==diff(um,s1,2)+diff(um,s2,2); subs(um,s1,0)==0; subs(diff(um,s1),s1,1)==0;
               subs(um,s2,0)==0; subs(um,s2,1)==0],'silent');
X = no_warning(@() polyopvar(um,PIE,'pie'),'16: 2D mixed');
PIEn = npie_struct(PIE);
vals = zero_vals(PIEn);
xm = 2-s1+s1*s2;
vals{main_comp(PIEn,um)} = xm;
valm = eval_pie(X,PIEn,vals);
chk(maxdiff(diff(diff(valm,s1,2),s2,2),xm)<tol,'16: u_s1s1s2s2 = x (mixed)');
chk(maxdiff([subs(valm,s1,0);subs(diff(valm,s1),s1,1);subs(valm,s2,0);subs(valm,s2,1)],zeros(4,1))<tol,'16: BCs (mixed)');

%% 17. Invalid inputs
y = pde_var(s1,[0,1]);
y2 = pde_var(s1,[0,1]);
w = pde_var('input',1);
PIE = convert([diff(y,t)==diff(y,s1,2)-y*diff(y,s1); diff(y2,t)==diff(y2,s1,2);
               subs(y,s1,0)==0; subs(y,s1,1)==0; subs(y2,s1,0)==0; subs(y2,s1,1)==0],'silent');
yo = pde_var(s1,[0,1]);                   % not in the PIE
chk_error(@() polyopvar(y,PIE,'pde'),'third input','17: third input not pie');
chk_error(@() polyopvar(y,PIE,1),'third input','17: third input numeric');
chk_error(@() polyopvar(y,[],'pie'),'PIE must be','17: no PIE');
chk_error(@() polyopvar(yo,PIE,'pie'),'not a PDE state','17: state not in the PIE');
chk_error(@() polyopvar([y;yo],PIE,'pie'),'not a PDE state','17: stack with a state not in the PIE');
chk_error(@() polyopvar([y;2*y2],PIE,'pie'),'state variable','17: stack with a multiple');
chk_error(@() polyopvar([y;diff(y2,s1)],PIE,'pie'),'state variable','17: stack with a derivative');
chk_error(@() polyopvar([y;subs(y2,s1,0)],PIE,'pie'),'state variable','17: stack with a boundary value');
chk_error(@() polyopvar([y;y+y2]),'state variable','17: stack with a sum');
chk_error(@() polyopvar([y;w]),'state variable','17: stack with an input');
chk_error(@() polyopvar([y;y*y2]),'state variable','17: stack with a product');
chk_error(@() polyopvar(diff(y,t)==diff(y,s1,2)),'state variable','17: equation');

%% 18. In an SOS program: for u(0) = u(1) = 0 and x = u_ss,
%% int u^2 <= c int x^2 holds iff c >= 1/pi^4 (~0.010266). The kernel of
%% T_pde'*T_pde needs degs 6 (default degrees: not certified for c = 10,
%% degs 4: numerical error). With degs 6, c = 0.0104 is certified and
%% c = 0.0102 is not (numerr 2, as for c = 0.009; measured 12/02/2026)
uh = pde_var(s1,[0,1]);
PIE = convert([diff(uh,t)==diff(uh,s1,2); subs(uh,s1,0)==0; subs(uh,s1,1)==0],'silent');
X = polyopvar(uh,PIE,'pie');
x = npie_struct(PIE).x;
opts = struct('degs',6);
chk(is_certified(x,0.0104*(x'*x)-X'*X,opts),'18: int u^2 <= 0.0104 int u_ss^2 certified');
chk(~is_certified(x,0.0102*(x'*x)-X'*X,opts),'18: int u^2 <= 0.0102 int u_ss^2 (false) not certified');

%% 19. States on s1 and s2 with the same domain [0,1]: if convert merges
%% s2 into s1, ub comes in s1, with a warning; else in s2, without
ua = pde_var(s1,[0,1]);
ub = pde_var(s2,[0,1]);
evalc('PIE = npie_struct(convert([diff(ua,t)==diff(ua,s1,2)+int(ub,s2,0,1); diff(ub,t)==diff(ub,s2,2); subs(ua,s1,0)==0; subs(ua,s1,1)==0; subs(ub,s2,0)==0; subs(ub,s2,1)==0],''silent''));');
is_merged = numel(PIE.space.vars)==1;
fprintf('Test_polyopvar_pdevar, case 19: variables of the PIE: %s\n',strjoin(PIE.space.vars,','));
no_warning(@() polyopvar(ua,PIE,'pie'),'19: ua');
lastwarn('');
Ub = polyopvar(ub,PIE,'pie');
[~,wid] = lastwarn;
chk(strcmp(wid,'pdevar2polyopvar:rescaledVars')==is_merged,'19: warning iff merged');
vb = PIE.space.vars{depvar_of(PIE,main_comp(PIE,ub))};
chk(isequal(Ub.vars.out,{vb}),'19: in the variable of the PIE');
vals = zero_vals(PIE);
pvars = struct('s1',s1,'s2',s2);
sb = pvars.(vb);
xb = 1-sb^2;
vals{main_comp(PIE,ub)} = xb;
bval = eval_pie(Ub,PIE,vals);
chk(maxdiff(diff(bval,sb,2),xb)<tol && maxdiff(subs(bval,sb,0),0)<tol && maxdiff(subs(bval,sb,1),0)<tol,'19: ub = T_pde*x');
% The naming form: the same variable
lastwarn('');
Yb = polyopvar(ub,PIE);
[~,wid] = lastwarn;
chk(strcmp(wid,'pdevar2polyopvar:rescaledVars')==is_merged && isequal(Yb.vars.in,{vb}),'19: naming form');

%% 20. A delay in ua(s1), s1 in [0,1], and ub(s2), s2 in [0,2]: convert
%% merges s2 into s1 and rescales both to [-1,1] (r = 2*s1-1 = s2-1).
%% Nonlinear, so that convert returns an npie_struct (case 14: linear)      % DJ (CC), 12/05/2026
ua = pde_var(s1,[0,1]);
ub = pde_var(s2,[0,2]);
evalc(['PIE = convert([diff(ua,t)==diff(ua,s1,2)-0.5*subs(ua,t,t-1)+int(ub,s2,0,2)-ua*ua; diff(ub,t)==diff(ub,s2,2); ', ...
    'subs(ua,s1,0)==0; subs(ua,s1,1)==0; subs(ub,s2,0)==0; subs(ub,s2,2)==0],''silent'');']);
jb = depvar_of(PIE,main_comp(PIE,ub));
chk(strcmp(PIE.space.vars{jb},'s1') && isequal(PIE.space.dom(jb,:),[-1,1]),'20: ub merged into s1 and rescaled');
lastwarn('');
Ya = polyopvar(ua,PIE);
[~,wida] = lastwarn;
lastwarn('');
Yb = polyopvar(ub,PIE);
[~,widb] = lastwarn;
chk(strcmp(wida,'pdevar2polyopvar:rescaledVars') && strcmp(widb,'pdevar2polyopvar:rescaledVars'),'20: warnings');
chk(isequal(Ya.vars.in,{'s1'}) && isequal(Ya.dom.in,[-1,1]) && isequal(Yb.vars.in,{'s1'}) && isequal(Yb.dom.in,[-1,1]),'20: on s1 in [-1,1]');
Xa = polyopvar(ua,PIE,'pie');
Xb = polyopvar(ub,PIE,'pie');
chk(isequal(Xa.vars.out,Ya.vars.in) && isequal(Xb.vars.out,Yb.vars.in) && isequal(Xb.dom.out,Yb.dom.in),'20: pie form on the same variables');
chk(isequal(polyopvar([ub;ua],PIE),[Yb;Ya]),'20: stack');
% History zero: d/dt int (ua^2+ub^2) dr = 2 int ua*(4ua_rr-0.5ua+int ub dr-ua^2)
% + 2 int ub*ub_rr dr, with ua_rr, ub_rr the main components; dV at
% history 0 directly, and affine in the history (as in case 14)             % DJ (CC), 12/05/2026
comps = state_comps(PIE,ua);
khist = setdiff(comps,main_comp(PIE,ua));
chk(isscalar(khist),'20: one history component');
vars_hist = PIE.space.vars(PIE.space.x.depmat(khist,:));
chk(isequal(vars_hist(:),{'s1';'s2'}),'20: history of ua on (s1,s2)');
vals = zero_vals(PIE);
xa = 1-3*s1+s1^2;       xb = 2*s1-1;
vals{main_comp(PIE,ua)} = xa;
vals{main_comp(PIE,ub)} = xb;
aval = eval_pie(Xa,PIE,vals);
bval = eval_pie(Xb,PIE,vals);
chk(maxdiff(diff(aval,s1,2),xa)<tol && maxdiff(diff(bval,s1,2),xb)<tol && ...
    maxdiff([subs(aval,s1,-1);subs(aval,s1,1);subs(bval,s1,-1);subs(bval,s1,1)],zeros(4,1))<tol,'20: ua, ub = T_pde*x');
dV = Liediff(Ya'*Ya+Yb'*Yb,PIE);
% DJ (CC), 12/05/2026: start (dV at the zero history directly)
dV0 = eval_pie(dV,PIE,vals);
dV_ref = 2*int(aval*(4*xa-0.5*aval+int(bval,s1,-1,1)-aval^2),s1,-1,1) + 2*int(bval*xb,s1,-1,1);
chk(maxdiff(dV0,dV_ref)<tol,'20: Liediff of int ua^2 + ub^2');
vals_b = vals;
vals_b{khist} = s1*s2-2*s2^2;
vals_c = vals;
vals_c{khist} = -vals_b{khist};
chk(maxdiff(eval_pie(dV,PIE,vals_b)+eval_pie(dV,PIE,vals_c),2*dV0)<tol,'20: dV affine in the history');
% DJ (CC), 12/05/2026: end

disp('Test_polyopvar_pdevar passed (20 cases).')


function vals = zero_vals(PIE)
% VALS = ZERO_VALS(PIE) returns zero values of the PIE state components.
%
% INPUTS
% - PIE:    'npie_struct' object;
%
% OUTPUTS
% - vals:   ncomp x 1 cell, vals{k} the zero vector of size
%           PIE.space.x.dims(k), for the components of PIE.space.x;
    dims = PIE.space.x.dims;
    vals = arrayfun(@(d) zeros(d,1),dims(:),'UniformOutput',false);
end

function comps = state_comps(PIE,u)
% COMPS = STATE_COMPS(PIE,U) returns the PIE components derived from the
% PDE state U.
%
% INPUTS
% - PIE:    'npie_struct' object returned by convert (or npie_struct of it);
% - u:      'pde_struct' object, a state declared with pde_var;
%
% OUTPUTS
% - comps:  indices of the rows of PIE.space.x with pde2pie.x.idx(k,1) the
%           PDE state of ID u.x{1}.ID;
    IDs = PIE.space_pde.x.ID(PIE.pde2pie.x.idx(:,1));
    comps = find(IDs(:)==u.x{1}.ID)';
end

function k = main_comp(PIE,u)
% K = MAIN_COMP(PIE,U) returns the PIE component of the state U on all of
% its variables, without time derivative or delay (e.g. u_ss).
%
% INPUTS
% - PIE, u: as in state_comps;
%
% OUTPUTS
% - k:      index of the row of PIE.space.x; error unless exactly one;
    comps = state_comps(PIE,u);
    m = PIE.pde2pie.x;
    idx_pde = find(PIE.space_pde.x.ID==u.x{1}.ID);
    nvars_u = nnz(PIE.space_pde.x.depmat(idx_pde,:));
    is_main = m.tdiff(comps)==0 & m.delay(comps)==0 & sum(PIE.space.x.depmat(comps,:),2)==nvars_u;
    k = comps(is_main);
    if ~isscalar(k)
        error("Test_polyopvar_pdevar: no unique main component of the state.")
    end
end

function j = depvar_of(PIE,k)
% J = DEPVAR_OF(PIE,K) returns the variable of the PIE on which component
% K depends, for a component on one variable.
%
% INPUTS
% - PIE:    'npie_struct' object; k: index of a row of PIE.space.x;
%
% OUTPUTS
% - j:      index in PIE.space.vars; error unless exactly one;
    j = find(PIE.space.x.depmat(k,:));
    if ~isscalar(j)
        error("Test_polyopvar_pdevar: the component does not depend on one variable.")
    end
end

function val = eval_pie(X,PIE,vals)
% VAL = EVAL_PIE(X,PIE,VALS) evaluates the polyopvar X in the PIE states at
% the values VALS of the PIE components.
%
% INPUTS
% - X:      'polyopvar' object in (some of) the states PIE.x;
% - PIE:    'npie_struct' object whose components X uses;
% - vals:   ncomp x 1 cell, values of the components of PIE.space.x;
%
% OUTPUTS
% - val:    'polynomial' (or 'double') value of X;
    [is_comp,loc] = ismember(X.varname,PIE.space.x.varname);
    if ~all(is_comp)
        error("Test_polyopvar_pdevar: X has states that are not PIE states.")
    end
    val = apply_poly(X,vals(loc));
end

function check_aux(PIE,u,xmain,bcs,tol,lbl)
% CHECK_AUX(PIE,U,XMAIN,BCS,TOL,LBL) checks X = polyopvar(U,PIE,'pie') for
% a state with an auxiliary constant component (Neumann, periodic BCs):
% X_ss = XMAIN, the BCs, and X shifted by a nonzero constant times the
% auxiliary value.
%
% INPUTS
% - PIE:    'npie_struct' object;
% - u:      'pde_struct' object, a scalar state on s1;
% - xmain:  'polynomial' in s1, value of the main component (u_ss);
% - bcs:    function handle, BCS(V) the column of BC residuals of V;
% - tol:    tolerance; lbl: 'char' name of the case;
    pvar s1
    X = no_warning(@() polyopvar(u,PIE,'pie'),lbl);
    comps = state_comps(PIE,u);
    kmain = main_comp(PIE,u);
    kaux = setdiff(comps,kmain);
    chk(isscalar(kaux) && ~any(PIE.space.x.depmat(kaux,:)),[lbl,': one constant auxiliary component']);
    vals = zero_vals(PIE);
    vals{kmain} = xmain;
    va = eval_pie(X,PIE,vals);
    vals{kaux} = 1;
    vb = eval_pie(X,PIE,vals);
    chk(maxdiff(diff(va,s1,2),xmain)<tol && maxdiff(bcs(va),0*bcs(va))<tol,[lbl,': u_ss = x, BCs']);
    shift = polynomial(vb-va);
    chk(maxdiff(diff(shift,s1),0)<tol && abs(double(subs(shift,s1,0)))>1e-6,[lbl,': constant component shifts u']);
end

function is_ok = is_certified(x,f,opts)
% IS_OK = IS_CERTIFIED(X,F,OPTS) returns true if piesos_ineq certifies
% F >= 0 for the functional F of the states X.
%
% INPUTS
% - x:      'polyopvar' object, the states;
% - f:      scalar 'polyopvar' functional of x;
% - opts:   struct, options of piesos_ineq;
%
% OUTPUTS
% - is_ok:  logical, true if the SOS program is solved (feasible): no
%           infeasibility, no numerical failure (SeDuMi reports numerr 2
%           with pinf = dinf = 0 for c < 1/pi^4), feasratio near 1, as
%           in the executives (PIESOS_stability_global);
    prog = piesos_program(x);
    [prog,~] = piesos_ineq(prog,f,opts);
    [prog,~] = sosposmatr(prog,1);
    evalc('[prog,info] = sossolve(prog);');
    is_ok = ~(info.pinf || info.dinf || info.numerr) && abs(info.feasratio-1)<=0.1;
end

function X = no_warning(fn,lbl)
% X = NO_WARNING(FN,LBL) calls FN() and errors if it gives a warning.
%
% INPUTS
% - fn:     function handle without inputs;
% - lbl:    'char', the name of the case;
    lastwarn('');
    X = fn();
    [msg,~] = lastwarn;
    if ~isempty(msg)
        error("Test_polyopvar_pdevar failed: unexpected warning (%s): %s",lbl,msg)
    end
end

function d = maxdiff(A,B)
% D = MAXDIFF(A,B) returns the largest absolute coefficient of A-B.
%
% INPUTS
% - A, B:   'double' or 'polynomial' arrays of equal size;
%
% OUTPUTS
% - d:      scalar 'double', 0 if A-B is zero.
    Dpoly = polynomial(A-B);
    d = max([0;abs(full(Dpoly.coefficient(:)))]);
end
function chk(cond,msg)
% CHK(COND,MSG) throws an error naming the case MSG if COND is false.
%
% INPUTS
% - cond:   'logical' scalar, the condition to check;
% - msg:    'char', the name of the case;
    if ~cond
        error("Test_polyopvar_pdevar failed: %s.",msg)
    end
end
function chk_error(fn,varargin)
% CHK_ERROR(FN,MSG) throws an error naming the case MSG if FN() does not
% throw an error; CHK_ERROR(FN,NEEDLE,MSG) also if the message of that
% error does not contain NEEDLE (the two forms of the merged tests).
%
% INPUTS
% - fn:     'function_handle' without inputs, the call expected to fail;
% - needle: (optional) 'char', part of the expected error message;
% - msg:    'char', the name of the case;
    msg = varargin{end};                                                    % DJ (CC), 12/02/2026
    needle = '';                                                            % DJ (CC), 12/02/2026
    if numel(varargin)==2                                                   % DJ (CC), 12/02/2026
        needle = varargin{1};                                               % DJ (CC), 12/02/2026
    end                                                                     % DJ (CC), 12/02/2026
    try
        fn();
%     catch                                                                 % DJ (CC), 12/02/2026 (was)
%         return                                                            % DJ (CC), 12/02/2026 (was)
    catch ME                                                                % DJ (CC), 12/02/2026
        if ~contains(ME.message,needle)                                     % DJ (CC), 12/02/2026
            error("Test_polyopvar_pdevar failed: wrong error (%s): %s",msg,ME.message)   % DJ (CC), 12/02/2026
        end                                                                 % DJ (CC), 12/02/2026
        return                                                              % DJ (CC), 12/02/2026
    end
    error("Test_polyopvar_pdevar failed: no error thrown (%s).",msg)
end
