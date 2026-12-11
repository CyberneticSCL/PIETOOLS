function Test_tensopvar_scale_op()
% Test_tensopvar_scale_op.m -- the method scale_op of 'tensopvar'
% (polyopvar/@tensopvar/scale_op.m), which poses a tensor-PI operator on a
% new domain, P_new = V*P*inv(V) with (V*u)(sbar) = u(a+b*sbar) in every
% copy of each variable. One local function for each case:
%   case_random     random operators (rand_tensopvar: 1-3 factors, 1-2
%                   terms, otype [1,2] or [2,2], variables s1, s2, s3 in
%                   random roles), in each input form (named variables,
%                   all variables, the default, a map), intervals reversed
%                   at times: against the definition through apply_op (the
%                   copies s_1, s_2, ... of an output variable mapped as
%                   s), the domain, otype, dimensions and degrees,
%                   norm_fac with the number of copies (deps), var_map
%   case_nested     a nested factor (a 'tensopvar' as factor)
%   case_identity   unchanged intervals return the operator itself
%
% The oracle is the definition, (P_new*Xbar)(sbar) = (P*X)(a+b*sbar) for
% X(s) = Xbar((s-a)/b), the input of each factor, with both sides computed
% by apply_op. Needs rand_sopvar (PIETOOLS testing_codes/private/sopvar/
% Testfolder/sdopvar) on the path, and rand_tensopvar (this folder).
%
% DJ (CC), 12/10/2026: Initial coding;

cases = {@case_random, @case_nested, @case_identity};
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
    error('Test_tensopvar_scale_op: %d of %d cases failed.',nfail,numel(cases));
end
fprintf('Test_tensopvar_scale_op: all %d cases passed.\n',numel(cases));
end

%% --------------------------------------------------------------------------
function case_random()
% case_random -- random tensor-PI operators, each input form
    tol = 1e-9;
    rng(1);
    warning('off','sopvar:noncanonicalMultiplier');
    names = {'s1','s2','s3'};
    doms = [0,1; -1,2; 0.5,1.5];
    ntype = zeros(1,2);     nflip = 0;
    for t=1:60
        otype = [1+mod(t,2),2];
        C = rand_op(names,doms,randi(3),randi(2),otype);
        vars_C = union(C.vars.out(:),C.vars.in(:));
        [args,a,b] = rand_spec(vars_C,names,doms,1+mod(t,4));
        [C_new,norm_fac,var_map] = scale_op(C,args{:});
        label = sprintf('t=%d otype=%s',t,mat2str(otype));
        check_op(C,C_new,a,b,names,doms,tol,label);
        % norm_fac: prod |b_k|^(-d_k/2), d_k copies (deps) of s_k
        [~,idcs_in] = ismember(C.vars.in,names);    [~,idcs_out] = ismember(C.vars.out,names);
        fac_ref = [prod(reshape(abs(b(idcs_in)),1,[]).^(-C.deps.in/2)), prod(reshape(abs(b(idcs_out)),1,[]).^(-C.deps.out/2))];
        if any(abs([norm_fac.in,norm_fac.out]-fac_ref)>1e-12*fac_ref)
            error("case_random failed %s: norm_fac is %s, expected %s.",label,mat2str([norm_fac.in,norm_fac.out]),mat2str(fac_ref))
        end
        % var_map: the variables of C, sorted
        [~,idcs] = ismember(vars_C,names);
        if ~isequal(var_map.vars,reshape(vars_C,1,[])) || any(abs(var_map.offset-a(idcs))>1e-12*max(1,abs(a(idcs)))) ...
                || any(abs(var_map.scale-b(idcs))>1e-12*abs(b(idcs)))
            error("case_random failed %s: var_map is wrong.",label)
        end
        ntype(otype(1)) = ntype(otype(1))+1;
        nflip = nflip + any(b(idcs)<0);
    end
    if any(ntype<20) || nflip<10
        error("case_random failed: setup: %s operators per otype(1), %d with a reflection.",mat2str(ntype),nflip)
    end
    fprintf('case_random passed (%s operators with otype(1) = 1, 2; %d with a reflection).\n',mat2str(ntype),nflip)
end

%% --------------------------------------------------------------------------
function case_nested()
% case_nested -- a 'tensopvar' as factor: rescaled by its own scale_op
    tol = 1e-9;
    rng(2);
    warning('off','sopvar:noncanonicalMultiplier');
    names = {'s1','s2','s3'};
    doms = [0,1; -1,2; 0.5,1.5];
    for t=1:15
        A = rand_op(names,doms,2,1,[1,2]);
        B = rand_op(names,doms,1,1,[1,2]).ops{1};
        N = tensopvar();    N.otype = [2,2];    N.ops = {A,B};      N = initialize(N);
        vars_N = union(N.vars.out(:),N.vars.in(:));
        [args,a,b] = rand_spec(vars_N,names,doms,1+mod(t,4));
        N_new = scale_op(N,args{:});
        if ~isa(N_new.ops{1},'tensopvar')
            error("case_nested failed t=%d: the nested factor is no longer a 'tensopvar'.",t)
        end
        check_op(N,N_new,a,b,names,doms,tol,sprintf('t=%d',t));
    end
end

%% --------------------------------------------------------------------------
function case_identity()
% case_identity -- the same intervals return the operator
    rng(3);
    warning('off','sopvar:noncanonicalMultiplier');
    names = {'s1','s2','s3'};
    doms = [0,1; -1,2; 0.5,1.5];
    C = rand_op(names,doms,2,2,[2,2]);
    vars_C = union(C.vars.out(:),C.vars.in(:));
    [~,idcs] = ismember(vars_C,names);
    [C_new,norm_fac] = scale_op(C,vars_C,doms(idcs,:));
    if ~isequal(C_new,C) || norm_fac.in~=1 || norm_fac.out~=1
        error("case_identity failed: the same intervals changed the operator.")
    end
end

%% ---- helpers --------------------------------------------------------------

function C = rand_op(names,doms,d,nterms,otype)
% Random 'tensopvar' with d factors and nterms terms, the factors mapping
% between random subsets of names (each variable used by some factor)
while true
    is_in = rand(1,numel(names))<0.6;       is_out = rand(1,numel(names))<0.6;
    if any(is_in) || any(is_out), break, end
end
vars = struct('in',{names(is_in)},'out',{names(is_out)});
dom = struct('in',doms(is_in,:),'out',doms(is_out,:));
depmat = struct('in',rand(d,nnz(is_in))<0.6,'out',rand(d,nnz(is_out))<0.6);
depmat.in(randi(d),~any(depmat.in,1)) = true;
depmat.out(randi(d),~any(depmat.out,1)) = true;
dims = [randi(2,d,1),randi(2,d,1)];
if otype(1)==1
    dims(:,1) = dims(1,1);
end
C = rand_tensopvar(dims,vars,dom,depmat,nterms,otype,1,0.6);
end

function [args,a,b] = rand_spec(vars_P,names,doms,form)
% Random input to scale_op, and the change of variables s = a+b*sbar of
% each of names (a = 0, b = 1 if unchanged): 1 named variables (char or
% pvars), 2 all variables of the operator in sorted order, 3 the default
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
is_rev = rand(n,1)<0.3;
dom(is_rev,:) = dom(is_rev,[2,1]);
end

function [a,b] = ab_of(dom_old,dom_new)
% s = a+b*sbar maps the first column of dom_new to the lower limit of
% dom_old, the second to the upper
b = (dom_old(:,2)-dom_old(:,1))./(dom_new(:,2)-dom_new(:,1));
a = dom_old(:,1)-b.*dom_new(:,1);
end

function check_op(C,C_new,a,b,names,doms,tol,label)
% C_new against the definition through apply_op, and its domain, otype,
% dimensions and degrees
if ~isa(C_new,'tensopvar') || ~isequal(C_new.otype,C.otype) || ~isequal(C_new.matdim,C.matdim) ...
        || ~isequal(C_new.deps,C.deps) || ~isequal(C_new.vars,C.vars) || ~isequal(size(C_new.ops),size(C.ops))
    error("failed %s: otype, dimensions, degrees, variables or terms changed.",label)
end
for side = {'in','out'}
    [~,idcs] = ismember(C.vars.(side{1}),names);
    dom_ref = sort([(doms(idcs,1)-a(idcs))./b(idcs),(doms(idcs,2)-a(idcs))./b(idcs)],2);
    chk_dom(C_new.dom.(side{1}),dom_ref,[label,', dom.',side{1}]);
end
% One input per leaf factor, in order, each in the input variables of its
% factor
leaves = leaf_factors(C);
Xbar = cell(1,numel(leaves));   X = Xbar;
for j=1:numel(leaves)
    Xbar{j} = rand_fun(leaves{j}.vars.in,leaves{j}.dims(2));
    X{j} = map_fun(Xbar{j},names,a,b,'in');
end
assert_close(apply_op(C_new,Xbar),map_fun(apply_op(C,X),names,a,b,'out'),tol,label);
end

function leaves = leaf_factors(C)
% The 'sopvar' factors of the first term of C, nested ones in order
leaves = {};
for j=1:size(C.ops,2)
    if isa(C.ops{1,j},'tensopvar')
        leaves = [leaves,leaf_factors(C.ops{1,j})]; %#ok<AGROW>
    else
        leaves = [leaves,C.ops(1,j)]; %#ok<AGROW>
    end
end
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
