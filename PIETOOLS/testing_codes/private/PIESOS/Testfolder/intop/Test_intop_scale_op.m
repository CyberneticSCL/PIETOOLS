function Test_intop_scale_op()
% Test_intop_scale_op.m -- the method scale_op of 'intop'
% (polyopvar/@intop/scale_op.m), which poses a functional on a new domain,
% P_new = P*inv(V) with (V*v)(sbar) = v(a+b*sbar) in every copy of each
% variable. One local function for each case:
%   case_random     random functionals (rand_intop: variables s1, s2, s3 in
%                   random subsets, 1-3 copies each, kernel degree 1-2),
%                   in each input form (named variables, all variables, the
%                   default, a map), intervals reversed at times: against
%                   the definition through apply_op, isvalid (the intmat of
%                   a reflection is still ordered), the variables, degrees,
%                   dimensions and domain, norm_fac with the copies,
%                   var_map
%   case_dvars      kernels with decision variables: the same, the outputs
%                   'dpvar' objects
%   case_known      functionals rescaled by hand: int s*v on [0,2] and
%                   reflected, and the double integral over s1<s2 reflected
%                   (intmat [0,2,0,3] becomes [2,3,0,3])
%   case_in_tensop  an 'intop' block of a 'tensopmat', and an 'intop'
%                   factor of a 'tensopvar', through their scale_op
%   case_identity   unchanged intervals return the functional itself
%
% The oracle is the definition, P_new*vbar = P*v for v(s) = vbar((s-a)/b),
% both computed by apply_op. Needs rand_intop (this folder), rand_sopvar
% (PIETOOLS testing_codes/private/sopvar/Testfolder/sdopvar), rand_poly
% and rand_dpvar (PIETOOLS testing_codes/private/misc) on the path.
%
% DJ (CC), 12/10/2026: Initial coding;

cases = {@case_random, @case_dvars, @case_known, @case_in_tensop, @case_identity};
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
    error('Test_intop_scale_op: %d of %d cases failed.',nfail,numel(cases));
end
fprintf('Test_intop_scale_op: all %d cases passed.\n',numel(cases));
end

%% --------------------------------------------------------------------------
function case_random()
% case_random -- random functionals, each input form
    tol = 1e-9;
    rng(1);
    names = {'s1','s2','s3'};
    doms = [0,1; -1,2; 0.5,1.5];
    nflip = 0;  ncopies = 0;
    for t=1:80
        K = rand_fun_op(names,doms,0);
        [args,a,b] = rand_spec(K.vars.in,names,doms,1+mod(t,4));
        [K_new,norm_fac,var_map] = scale_op(K,args{:});
        label = sprintf('t=%d degs=%s',t,mat2str(K.deps.in));
        check_op(K,K_new,a,b,names,doms,tol,label);
        % norm_fac: prod |b_k|^(-d_k/2), d_k copies of s_k; out 1
        [~,idcs] = ismember(K.vars.in,names);
        fac_ref = prod(reshape(abs(b(idcs)),1,[]).^(-K.deps.in/2));
        if abs(norm_fac.in-fac_ref)>1e-12*fac_ref || norm_fac.out~=1
            error("case_random failed %s: norm_fac is %s, expected %s.",label,mat2str([norm_fac.in,norm_fac.out]),mat2str([fac_ref,1]))
        end
        if ~isequal(var_map.vars,K.vars.in) || any(abs(var_map.offset-a(idcs))>1e-12*max(1,abs(a(idcs)))) ...
                || any(abs(var_map.scale-b(idcs))>1e-12*abs(b(idcs)))
            error("case_random failed %s: var_map is wrong.",label)
        end
        is_flip = b(idcs)<0;
        nflip = nflip + any(is_flip);
        ncopies = ncopies + any(is_flip(:)' & K.deps.in>1);
    end
    if nflip<20 || ncopies<10
        error("case_random failed: setup: %d with a reflection, %d with a reflected variable of several copies.",nflip,ncopies)
    end
    fprintf('case_random passed (%d with a reflection, %d of a variable with several copies).\n',nflip,ncopies)
end

%% --------------------------------------------------------------------------
function case_dvars()
% case_dvars -- kernels with decision variables
    tol = 1e-9;
    rng(2);
    names = {'s1','s2','s3'};
    doms = [0,1; -1,2; 0.5,1.5];
    for t=1:20
        K = rand_fun_op(names,doms,3);
        [args,a,b] = rand_spec(K.vars.in,names,doms,1+mod(t,4));
        K_new = scale_op(K,args{:});
        if ~isequal(K_new.Zd,K.Zd)
            error("case_dvars failed t=%d: the decision variables changed.",t)
        end
        check_op(K,K_new,a,b,names,doms,tol,sprintf('t=%d',t));
    end
end

%% --------------------------------------------------------------------------
function case_known()
% case_known -- rescaled by hand
    tol = 1e-12;
    pvar s1_dum1
    % int_0^1 s*v(s) ds on [0,2]: s = sbar/2, int_0^2 (sbar/4)*vbar dsbar
    K = intop({s1_dum1},[0,2],{'s1'},[0,1]);
    K_new = scale_op(K,'s1',[0,2]);
    chk_kernel(K_new,s1_dum1/4,tol,'int s*v on [0,2]');
    % ... on [1,0]: s = 1-sbar, int_0^1 (1-sbar)*vbar dsbar
    K_new = scale_op(K,'s1',[1,0]);
    if ~isequal(K_new.intmat{1},[0,2])
        error("case_known failed reflected: intmat is %s, expected [0,2].",mat2str(K_new.intmat{1}))
    end
    chk_kernel(K_new,1-s1_dum1,tol,'int s*v on [1,0]');
    % int_0^1 int_0^s2 v(s1,s2) ds1 ds2 reflected: s1 >= s2, intmat [2,3,0,3]
    K = intop({1},[0,2,0,3],{'s1'},[0,1]);
    K_new = scale_op(K,'s1',[1,0]);
    if ~isequal(K_new.intmat{1},[2,3,0,3]) || ~isvalid(K_new)
        error("case_known failed double integral reflected: intmat is %s, expected [2,3,0,3].",mat2str(K_new.intmat{1}))
    end
    pvar s1_1 s1_2
    v = s1_1^2*s1_2 + 3*s1_1;       % its value: int_0^1 int_0^s2 v ds1 ds2
    vbar = subs(subs(v,s1_1,1-s1_1),s1_2,1-s1_2);   % v(1-sbar)
    chk_close(double(apply_op(K_new,vbar)),double(apply_op(K,v)),tol,'double integral reflected, value');
end

%% --------------------------------------------------------------------------
function case_in_tensop()
% case_in_tensop -- 'intop' parts of 'tensopmat' and 'tensopvar' objects
    tol = 1e-9;
    rng(4);
    warning('off','sopvar:noncanonicalMultiplier');
    names = {'s1','s2'};
    doms = [0,1; -1,2];
    for t=1:10
        dom_new = rand_intervals(2);
        [a,b] = ab_of(doms,dom_new);
        % A 'tensopmat' with one 'intop' block, a functional of v(s1,s2)
        K = rand_intop([1,1],names,doms,[1,1],1,0);
        C = tensopmat({K});
        C_new = scale_op(C,names,dom_new);
        vbar = rand_fun({'s1','s2'},1);     v = map_fun(vbar,names,a,b,'in');
        chk_close(double(apply_op(C_new,{vbar})),double(apply_op(C,{v})),tol,sprintf('t=%d, tensopmat',t));
        % A 'tensopvar' K o P, with P a 'sopvar' from L2[s2] to L2[s2]
        P = rand_sopvar([1,1],struct('in',{{'s2'}},'out',{{'s2'}}),doms(2,:),1,0.6);
        K1 = rand_intop([1,1],{'s1'},doms(1,:),1,1,0);
        N = tensopvar();    N.otype = [2,2];    N.ops = {K1,P};     N = initialize(N);
        N_new = scale_op(N,names,dom_new);
        x1bar = rand_fun({'s1'},1);     x2bar = rand_fun({'s2'},1);
        x1 = map_fun(x1bar,names,a,b,'in');    x2 = map_fun(x2bar,names,a,b,'in');
        assert_close(apply_op(N_new,{x1bar,x2bar}),map_fun(apply_op(N,{x1,x2}),names,a,b,'out'),tol,sprintf('t=%d, tensopvar',t));
    end
end

%% --------------------------------------------------------------------------
function case_identity()
% case_identity -- the same intervals return the functional
    rng(5);
    K = rand_fun_op({'s1','s2','s3'},[0,1; -1,2; 0.5,1.5],0);
    [K_new,norm_fac] = scale_op(K,K.vars.in,K.dom.in);
    if ~isequal(K_new,K) || norm_fac.in~=1 || norm_fac.out~=1
        error("case_identity failed: the same intervals changed the functional.")
    end
end

%% ---- helpers --------------------------------------------------------------

function K = rand_fun_op(names,doms,q)
% Random functional on a random nonempty subset of names, 1-3 copies of
% each variable, kernel degree 1-2, q decision variables
is_var = false(1,numel(names));
while ~any(is_var)
    is_var = rand(1,numel(names))<0.6;
end
nvars = nnz(is_var);
degs = randi(3,1,nvars);
if sum(degs)>4
    degs = min(degs,2);     % keep the number of terms moderate
end
K = rand_intop(randi(2,1,2),names(is_var),doms(is_var,:),degs,randi(2),q);
end

function check_op(K,K_new,a,b,names,doms,tol,label)
% K_new against the definition through apply_op, and its fields
if ~isa(K_new,'intop') || ~isequal(K_new.vars,K.vars) || ~isequal(K_new.deps,K.deps) || ~isequal(K_new.matdim,K.matdim) ...
        || ~isequal(size(K_new.params),size(K.params)) || ~isequal(K_new.Zd,K.Zd)
    error("failed %s: variables, degrees, dimensions, terms or decision variables changed.",label)
end
[logval,errmsg] = isvalid(K_new);
if ~logval
    error("failed %s: the functional is not valid: %s",label,errmsg)
end
[~,idcs] = ismember(K.vars.in,names);
dom_ref = sort([(doms(idcs,1)-a(idcs))./b(idcs),(doms(idcs,2)-a(idcs))./b(idcs)],2);
chk_dom(K_new.dom.in,dom_ref,[label,', dom.in']);
% A polynomial in the copies of the variables (or in s for one copy)
copies = K.varnames.in;
vbar = rand_fun([cell(1,0),copies{:}],K.matdim(2));
v = map_fun(vbar,names,a,b,'in');
c_new = apply_op(K_new,vbar);       c_ref = apply_op(K,v);
if isa(c_ref,'dpvar') || isa(c_new,'dpvar')
    D = c_new-c_ref;
    err = full(max([0;abs(D.C(:))]));     scale = full(max([1;abs(c_ref.C(:))]));
    if err>tol*scale
        error("failed %s: residual %.3e (largest coefficient %.3e).",label,err,scale)
    end
else
    chk_close(double(c_new),double(c_ref),tol,label);
end
end

function chk_kernel(K,kernel_ref,tol,label)
% The single kernel of K equals kernel_ref
D = polynomial(K.kernels{1})-polynomial(kernel_ref);
err = full(max([0;abs(nonzeros(D.coefficient))]));
if err>tol
    error("case_known failed %s: the kernel differs by %.3e.",label,err)
end
end

function [args,a,b] = rand_spec(vars_P,names,doms,form)
% Random input to scale_op, and the change of variables s = a+b*sbar of
% each of names (a = 0, b = 1 if unchanged): 1 named variables (char or
% pvars), 2 all variables of the functional, 3 the default [-1,1], 4 a map
% of all names. Intervals reversed at times.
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
