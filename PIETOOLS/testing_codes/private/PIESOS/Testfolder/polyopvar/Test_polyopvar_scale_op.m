function Test_polyopvar_scale_op()
% Test_polyopvar_scale_op.m -- the method scale_op of 'polyopvar'
% (polyopvar/@polyopvar/scale_op.m), which poses a distributed polynomial
% P(x) = C*Z(x) on a new domain, P_new(x) = V*P(inv(V)*x) with
% (V*u)(sbar) = u(a+b*sbar) in every copy of each variable. One local
% function for each case:
%   case_random     random polynomials of states x (size 1-2, on s1, s2)
%                   and z (on s1): A*x, (A*x).*(B*x), x.*x, [A*x;z], the
%                   functionals
%                   <A*x,B*x> and int(A*x), A, B random 'sopvar' objects
%                   with outputs on s1, s2, s3 in random roles; in each
%                   input form, intervals reversed at times: against the
%                   definition through apply_poly, the domains, states,
%                   monomials and dimensions, norm_fac per state and per
%                   row-block, var_map
%   case_sos        the Lyapunov functional of Chapter 5 of the manual,
%                   V = V0 + <u,u> with V0 from piesos_sosvar (decision
%                   variables), and V(T*x) for the PIE state x
%   case_adjoint    an adjoint is refused; rescaling U and V instead gives
%                   Ubar'*Vbar = (U'*V)/|b| for an output variable s1
%   case_identity   unchanged intervals return the polynomial itself
%
% The oracle is the definition, P_new(xbar) = P(x)(a+b*sbar) for x(s) =
% xbar((s-a)/b), both computed by apply_poly. Needs rand_polyopvar (this
% folder) and rand_sopvar (PIETOOLS testing_codes/private/sopvar/
% Testfolder/sdopvar) on the path.
%
% DJ (CC), 12/10/2026: Initial coding;

cases = {@case_random, @case_sos, @case_adjoint, @case_identity};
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
    error('Test_polyopvar_scale_op: %d of %d cases failed.',nfail,numel(cases));
end
fprintf('Test_polyopvar_scale_op: all %d cases passed.\n',numel(cases));
end

%% --------------------------------------------------------------------------
function case_random()
% case_random -- random polynomials, each input form
    tol = 1e-9;
    rng(1);
    warning('off','sopvar:noncanonicalMultiplier');
    names = {'s1','s2','s3'};
    doms = [0,1; -1,2; 0.5,1.5];
    kinds = {'A*x','(A*x).*(B*x)','x.*x','[A*x;z]','<A*x,B*x>','int(A*x)'};
    nkind = zeros(1,numel(kinds));      nflip = 0;
    for t=1:48
        [P,kind] = rand_poly_op(names,doms,1+mod(t,numel(kinds)),kinds);
        [args,a,b] = rand_spec(union(P.vars.out(:),P.vars.in(:)),names,doms,1+mod(floor(t/numel(kinds)),4));
        [P_new,norm_fac,var_map] = scale_op(P,args{:});
        label = sprintf('t=%d %s',t,kind);
        check_poly(P,P_new,a,b,names,doms,tol,label);
        % norm_fac: per state, over its variables; per row-block, with the
        % copies
        [~,idcs_in] = ismember(P.vars.in,names);    [~,idcs_out] = ismember(P.vars.out,names);
        fac_in = prod(reshape(abs(b(idcs_in)),1,[]).^(-double(P.depmat.in)/2),2);
        fac_out = prod(reshape(abs(b(idcs_out)),1,[]).^(-P.depmat.out/2),2);
        if ~isequal(size(norm_fac.in),size(fac_in)) || ~isequal(size(norm_fac.out),size(fac_out)) ...
                || any(abs(norm_fac.in-fac_in)>1e-12*fac_in) || any(abs(norm_fac.out-fac_out)>1e-12*fac_out)
            error("case_random failed %s: norm_fac is wrong.",label)
        end
        vars_P = reshape(union(P.vars.out(:),P.vars.in(:)),1,[]);
        [~,idcs] = ismember(vars_P,names);
        if ~isequal(var_map.vars,vars_P) || any(abs(var_map.offset-a(idcs))>1e-12*max(1,abs(a(idcs)))) ...
                || any(abs(var_map.scale-b(idcs))>1e-12*abs(b(idcs)))
            error("case_random failed %s: var_map is wrong.",label)
        end
        nkind(strcmp(kinds,kind)) = nkind(strcmp(kinds,kind))+1;
        nflip = nflip + any(b(idcs)<0);
    end
    if nflip<10
        error("case_random failed: setup: only %d polynomials with a reflection.",nflip)
    end
    fprintf('case_random passed (%s of %s; %d with a reflection).\n',mat2str(nkind),strjoin(kinds,', '),nflip)
end

%% --------------------------------------------------------------------------
function case_sos()
% case_sos -- functionals with decision variables, as in Chapter 5
    tol = 1e-9;
    rng(2);
    pvar t s
    u = pde_var(s,[0,1]);
    PDE = [diff(u,t)==diff(u,s,2)+9*u+u^2;
           subs(u,s,0)==0;      subs(u,s,1)==0];
    PIE = convert(PDE,'silent');
    x = PIE.x;      T = PIE.T;
    dpvar gam
    prog = piesos_program(x,gam);
    upde = polyopvar(PIE.space_pde.x.varname,s,[0,1]);
    Popts.degs = 2;     Popts.exclude = [0;1;1];
    [~,V0] = piesos_sosvar(prog,upde,Popts);
    V = V0 + upde'*upde;
    Vx = subs(V,upde,T*x);
    for dom_new = {[-1,1],[3,1]}
        [a,b] = ab_of([0,1],dom_new{1});
        for F = {V,Vx}
            F_new = scale_op(F{1},'s',dom_new{1});
            check_poly(F{1},F_new,a,b,{'s'},[0,1],tol,sprintf('dom_new %s, %s',mat2str(dom_new{1}),strjoin(F{1}.varname,',')));
        end
    end
end

%% --------------------------------------------------------------------------
function case_adjoint()
% case_adjoint -- an adjoint is refused; U, V rescaled instead
    tol = 1e-9;
    rng(3);
    warning('off','sopvar:noncanonicalMultiplier');
    names = {'s1'};     doms = [0,1];
    x = rand_polyopvar(1,1,names,doms);
    A = rand_sopvar([1,1],struct('in',{names},'out',{names}),doms,2,0.6);
    B = rand_sopvar([1,1],struct('in',{names},'out',{names}),doms,2,0.6);
    U = A*x;    V = B*x;
    is_refused = false;
    try
        scale_op(U','s1',[2,5]);
    catch err
        is_refused = contains(err.message,'adjoint');
    end
    if ~is_refused
        error("case_adjoint failed: an adjoint was not refused.")
    end
    % (Ubar'*Vbar)(xbar) = (U'*V)(x)/|b|, b = 1/3 or -1/3
    for dom_new = {[2,5],[5,2]}
        [a,b] = ab_of(doms,dom_new{1});
        F_new = scale_op(U,'s1',dom_new{1})'*scale_op(V,'s1',dom_new{1});
        F = U'*V;
        xbar = rand_fun(names,1);       xval = map_fun(xbar,names,a,b,'in');
        chk_close(double(apply_poly(F_new,{xbar})),double(apply_poly(F,{xval}))/abs(b),tol,...
                  sprintf('Ubar''*Vbar on %s',mat2str(dom_new{1})));
    end
end

%% --------------------------------------------------------------------------
function case_identity()
% case_identity -- the same intervals return the polynomial
    rng(4);
    warning('off','sopvar:noncanonicalMultiplier');
    names = {'s1','s2','s3'};
    doms = [0,1; -1,2; 0.5,1.5];
    P = rand_poly_op(names,doms,2,{'A*x','(A*x).*(B*x)'});
    vars_P = union(P.vars.out(:),P.vars.in(:));
    [~,idcs] = ismember(vars_P,names);
    [P_new,norm_fac] = scale_op(P,vars_P,doms(idcs,:));
    if ~isequal(P_new,P) || any(norm_fac.in~=1) || any(norm_fac.out~=1)
        error("case_identity failed: the same intervals changed the polynomial.")
    end
end

%% ---- helpers --------------------------------------------------------------

function [P,kind] = rand_poly_op(names,doms,k,kinds)
% A random polynomial of the kind kinds{k}: states x (size 1-2, on s1,
% s2) and z (on s1), operators A, B from L2[s1,s2] to a random subset of
% s1,s2,s3
kind = kinds{k};
x = rand_polyopvar(1,randi(2),names(1:2),doms(1:2,:));
nx = sum(x.dims.in);
is_out = false(1,3);
while ~any(is_out)
    is_out = rand(1,3)<0.5;
end
vars_A = struct('in',{names(1:2)},'out',{names(is_out)});
dom_A = struct('in',doms(1:2,:),'out',doms(is_out,:));
A = rand_sopvar([1,nx],vars_A,dom_A,1,0.6);
B = rand_sopvar([1,nx],vars_A,dom_A,1,0.6);
switch kind
    case 'A*x'
        P = A*x;
    case '(A*x).*(B*x)'
        P = (A*x).*(B*x);
    case 'x.*x'
        P = x(1).*x(1);
    case '[A*x;z]'
        z = polyopvar({'z'},names(1),doms(1,:));
        P = [A*x;z];
    case '<A*x,B*x>'
        P = innerprod(A*x,B*x);
    case 'int(A*x)'
        P = int(A*x);
end
end

function check_poly(P,P_new,a,b,names,doms,tol,label)
% P_new against the definition through apply_poly, and its fields
if ~isa(P_new,'polyopvar') || ~isequal(P_new.varname,P.varname) || ~isequal(P_new.Z,P.Z) || ~isequal(P_new.vars,P.vars) ...
        || ~isequal(P_new.dims,P.dims) || ~isequal(P_new.depmat,P.depmat)
    error("failed %s: states, monomials, variables or dimensions changed.",label)
end
for side = {'in','out'}
    [~,idcs] = ismember(P.vars.(side{1}),names);
    if isempty(idcs), continue, end
    dom_ref = sort([(doms(idcs,1)-a(idcs))./b(idcs),(doms(idcs,2)-a(idcs))./b(idcs)],2);
    chk_dom(P_new.dom.(side{1}),dom_ref,[label,', dom.',side{1}]);
end
% A value of each state in its variables, on the new and the old domain
xbar = cell(numel(P.varname),1);    xval = xbar;
for i=1:numel(P.varname)
    xbar{i} = rand_fun(P.vars.in(P.depmat.in(i,:)),P.dims.in(i));
    xval{i} = map_fun(xbar{i},names,a,b,'in');
end
Y_new = apply_poly(P_new,xbar);     Y_ref = apply_poly(P,xval);
if isa(Y_ref,'dpvar') || isa(Y_new,'dpvar')
    D = Y_new-Y_ref;
    err = full(max([0;abs(D.C(:))]));     scale = full(max([1;abs(Y_ref.C(:))]));
    if err>tol*scale
        error("failed %s: residual %.3e (largest coefficient %.3e).",label,err,scale)
    end
else
    assert_close(Y_new,map_fun(Y_ref,names,a,b,'out'),tol,label);
end
end

function [args,a,b] = rand_spec(vars_P,names,doms,form)
% Random input to scale_op, and the change of variables s = a+b*sbar of
% each of names (a = 0, b = 1 if unchanged): 1 named variables (char or
% pvars), 2 all variables of the polynomial in sorted order, 3 the default
% [-1,1], 4 a map of all names. Intervals reversed at times.
a = zeros(numel(names),1);      b = ones(numel(names),1);
switch form
    case 1
        sel = names(randperm(numel(names),randi(numel(names))));
        dom_sel = rand_intervals(numel(sel));
        if rand<0.5
            args = {sel,dom_sel};
        else
            args = {polynomial(sel(:)),dom_sel};
        end
        [~,idcs] = ismember(sel,names);
        [a(idcs),b(idcs)] = ab_of(doms(idcs,:),dom_sel);
    case 2
        dom_sel = rand_intervals(numel(vars_P));
        args = {dom_sel};
        [~,idcs] = ismember(vars_P,names);
        [a(idcs),b(idcs)] = ab_of(doms(idcs,:),dom_sel);
    case 3
        args = {};
        [~,idcs] = ismember(vars_P,names);
        [a(idcs),b(idcs)] = ab_of(doms(idcs,:),repmat([-1,1],numel(idcs),1));
    case 4
        dom_sel = rand_intervals(numel(names));
        [a,b] = ab_of(doms,dom_sel);
        args = {struct('vars',{names},'offset',a,'scale',b)};
end
end

function dom = rand_intervals(n)
% n random intervals [c,c+len], reversed to [c+len,c] at times
c = 2*randn(n,1);
dom = [c,c+0.25+3*rand(n,1)];
is_rev = rand(n,1)<0.35;
dom(is_rev,:) = dom(is_rev,[2,1]);
end

function [a,b] = ab_of(dom_old,dom_new)
% s = a+b*sbar maps the first column of dom_new to the lower limit of
% dom_old, the second to the upper
b = (dom_old(:,2)-dom_old(:,1))./(dom_new(:,2)-dom_new(:,1));
a = dom_old(:,1)-b.*dom_new(:,1);
end

function f = map_fun(f,names,a,b,side)
% side 'in': f((s-a)/b); side 'out': f(a+b*s), for each variable of f
% named as one of names, or as a copy s_1, s_2, ... of one
f = polynomial(f);
for i=1:numel(f.varname)
    k = find(strcmp(names,regexprep(f.varname{i},'_\d+$','')));
    if isempty(k)
        continue
    end
    s = polynomial(f.varname(i));
    if strcmp(side,'in')
        f = subs(f,s,(s-a(k))/b(k));
    else
        f = subs(f,s,a(k)+b(k)*s);
    end
end
end

function chk_dom(dom,dom_ref,label)
% Domains equal up to rounding
if ~isequal(size(dom),size(dom_ref)) || any(abs(dom(:)-dom_ref(:))>1e-12*max(1,abs(dom_ref(:))))
    error("failed %s: domain %s, expected %s.",label,mat2str(dom),mat2str(dom_ref))
end
end

function chk_close(X,Xref,tol,label)
% Arrays equal up to tol relative to the largest element of Xref
if ~isequal(size(X),size(Xref)) || any(abs(X(:)-Xref(:))>tol*max([1;abs(Xref(:))]))
    error("failed %s: %s, expected %s.",label,mat2str(X,6),mat2str(Xref,6))
end
end

function u = rand_fun(vnames,q)
% q x 1 polynomial of degree at most 2 in the variables vnames (cellstr)
parts = cell(q,1);
for i=1:q
    ui = polynomial(randn);
    for k=1:numel(vnames)
        vk = polynomial(vnames(k));
        ui = ui + randn*vk + randn*vk^2;
        for j=k+1:numel(vnames)
            ui = ui + randn*vk*polynomial(vnames(j));
        end
    end
    parts{i} = ui;
end
u = vertcat(parts{:});
end

function assert_close(Y,Yref,tol,label)
% Y and Yref polynomials (or doubles) of the same size, equal up to tol
% relative to the largest coefficient of Yref
Y = polynomial(Y);      Yref = polynomial(Yref);
if ~isequal(size(Y),size(Yref))
    error("failed %s: size %s, expected %s.",label,mat2str(size(Y)),mat2str(size(Yref)))
end
D = Y-Yref;
err = full(max([0;abs(nonzeros(D.coefficient))]));
scale = full(max([1;abs(nonzeros(Yref.coefficient))]));
if err>tol*scale
    error("failed %s: residual %.3e (largest coefficient %.3e).",label,err,scale)
end
end
