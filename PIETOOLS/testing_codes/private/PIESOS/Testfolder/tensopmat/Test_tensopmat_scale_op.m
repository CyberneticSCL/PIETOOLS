function Test_tensopmat_scale_op()
% Test_tensopmat_scale_op.m -- the method scale_op of 'tensopmat'
% (polyopvar/@tensopmat/scale_op.m), which poses a block matrix of
% tensor-PI operators on a new domain, P_new = V*P*inv(V) with
% (V*u)(sbar) = u(a+b*sbar) in every copy of each variable. One local
% function for each case:
%   case_random     random block matrices (rand_tensopmat: 1-3 x 1-3
%                   blocks, empty blocks, otype(1) 1 or 2, 1-2 terms; input
%                   variables s1, s2 and output variables s1, s2, s3, so
%                   that blocks share variables), in each input form,
%                   intervals reversed at times: against the definition
%                   through apply_op, the domain and dimensions, norm_fac
%                   per block with the number of copies (depmat), var_map
%   case_native     blocks acting on R: M(s) of type 'polynomial' becomes
%                   M(a+b*sbar), a 'double' block is unchanged, next to an
%                   operator block, through apply_op; a row of such blocks
%                   only, whose output space is the stored one
%   case_empty_column a column without blocks, whose input space is the
%                   stored one: its variable gets the new domain
%   case_identity   unchanged intervals return the object itself
%
% The oracle is the definition, (P_new*Xbar)(sbar) = (P*X)(a+b*sbar) for
% X(s) = Xbar((s-a)/b) (inputs in R unchanged), with both sides computed
% by apply_op. Needs rand_sopvar (PIETOOLS testing_codes/private/sopvar/
% Testfolder/sdopvar) on the path, and rand_tensopvar, rand_tensopmat
% (Testfolder/tensopvar, this folder).
%
% DJ (CC), 12/10/2026: Initial coding;

cases = {@case_random, @case_native, @case_empty_column, @case_identity};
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
    error('Test_tensopmat_scale_op: %d of %d cases failed.',nfail,numel(cases));
end
fprintf('Test_tensopmat_scale_op: all %d cases passed.\n',numel(cases));
end

%% --------------------------------------------------------------------------
function case_random()
% case_random -- random block matrices, each input form
    tol = 1e-9;
    rng(1);
    warning('off','sopvar:noncanonicalMultiplier');
    names = {'s1','s2','s3'};
    doms = [0,1; -1,2; 0.5,1.5];
    info = struct('vars_in_pool',{names(1:2)},'dom_in_pool',doms(1:2,:),...
                  'vars_out_pool',{names},'dom_out_pool',doms);
    nblk = 0;   nempty = 0;     nflip = 0;
    for t=1:40
        C = rand_tensopmat(randi(3),randi(3),[],[],[0,1],0.7,0.6,info,'s','s','rand',2,1);
        vars_C = union(C.vars.out(:),C.vars.in(:));
        [args,a,b] = rand_spec(vars_C,names,doms,1+mod(t,4));
        [C_new,norm_fac,var_map] = scale_op(C,args{:});
        label = sprintf('t=%d',t);
        % Dimensions, variables, domain, empty blocks
        if ~isa(C_new,'tensopmat') || ~isequal(C_new.dims,C.dims) || ~isequal(C_new.vars,C.vars) ...
                || ~isequal(C_new.depmat,C.depmat) || ~isequal(cellfun(@isempty,C_new.ops),cellfun(@isempty,C.ops))
            error("case_random failed %s: dimensions, variables, degrees or empty blocks changed.",label)
        end
        for side = {'in','out'}
            [~,idcs] = ismember(C.vars.(side{1}),names);
            dom_ref = sort([(doms(idcs,1)-a(idcs))./b(idcs),(doms(idcs,2)-a(idcs))./b(idcs)],2);
            chk_dom(C_new.dom.(side{1}),dom_ref,[label,', dom.',side{1}]);
        end
        % Against the definition: the input of each column-block in its
        % variables
        Xbar = cell(1,size(C.ops,2));   X = Xbar;
        for j=1:numel(Xbar)
            Xbar{j} = rand_fun(C.vars.in(C.depmat.in(j,:)>0),C.dims.in(j));
            X{j} = map_fun(Xbar{j},names,a,b,'in');
        end
        assert_close(apply_op(C_new,Xbar),map_fun(apply_op(C,X),names,a,b,'out'),tol,label);
        % norm_fac: prod |b_k|^(-d_k/2) per block, d_k copies (depmat)
        [~,idcs_in] = ismember(C.vars.in,names);    [~,idcs_out] = ismember(C.vars.out,names);
        fac_in = prod(reshape(abs(b(idcs_in)),1,[]).^(-C.depmat.in/2),2);
        fac_out = prod(reshape(abs(b(idcs_out)),1,[]).^(-C.depmat.out/2),2);
        if ~isequal(size(norm_fac.in),size(fac_in)) || ~isequal(size(norm_fac.out),size(fac_out)) ...
                || any(abs(norm_fac.in-fac_in)>1e-12*fac_in) || any(abs(norm_fac.out-fac_out)>1e-12*fac_out)
            error("case_random failed %s: norm_fac is wrong.",label)
        end
        % var_map: the variables of C, sorted
        [~,idcs] = ismember(vars_C,names);
        if ~isequal(var_map.vars,reshape(vars_C,1,[])) || any(abs(var_map.offset-a(idcs))>1e-12*max(1,abs(a(idcs)))) ...
                || any(abs(var_map.scale-b(idcs))>1e-12*abs(b(idcs)))
            error("case_random failed %s: var_map is wrong.",label)
        end
        nblk = nblk + nnz(~cellfun(@isempty,C.ops));
        nempty = nempty + nnz(cellfun(@isempty,C.ops));
        nflip = nflip + any(b(idcs)<0);
    end
    if nblk<80 || nempty<5 || nflip<8
        error("case_random failed: setup: %d blocks, %d empty blocks, %d objects with a reflection.",nblk,nempty,nflip)
    end
    fprintf('case_random passed (%d blocks, %d empty blocks, %d objects with a reflection).\n',nblk,nempty,nflip)
end

%% --------------------------------------------------------------------------
function case_native()
% case_native -- [T, M(s); [], D] from L2[s1] x R^2 to L2[s1] x R^2
    tol = 1e-9;
    rng(2);
    warning('off','sopvar:noncanonicalMultiplier');
    names = {'s1'};
    pvar s1
    for t=1:10
        dom = [0,1];
        T = rand_tensopvar([2,2],struct('in',{names},'out',{names}),dom,struct('in',true,'out',true),1,[1,2],2,0.6);
        M = [1+2*s1, -s1^2; 3*s1, 0.5];
        D = randn(2,2);
        C = tensopmat({T,M;[],D},struct('in',{names},'out',{names}),struct('in',dom,'out',dom));
        dom_new = 2*randn + [0,1]*(0.5+rand);
        if mod(t,2)
            dom_new = dom_new([2,1]);
        end
        [a,b] = ab_of(dom,dom_new);
        C_new = scale_op(C,'s1',dom_new);
        if ~isa(C_new.ops{1,2},'polynomial') || ~isequal(C_new.ops{2,2},D) || ~isempty(C_new.ops{2,1})
            error("case_native failed t=%d: the blocks on R are of the wrong type, or changed.",t)
        end
        assert_close(C_new.ops{1,2},map_fun(M,names,a,b,'out'),tol,sprintf('t=%d, M(a+b*sbar)',t));
        xbar = rand_fun(names,2);       x = map_fun(xbar,names,a,b,'in');
        c = randn(2,1);
        assert_close(apply_op(C_new,{xbar,c}),map_fun(apply_op(C,{x,c}),names,a,b,'out'),tol,sprintf('t=%d',t));
        % A row of a block M(s) only: its output space is the stored one
        C = tensopmat({M},struct('in',{{}},'out',{names}),struct('in',zeros(0,2),'out',dom));
        C_new = scale_op(C,'s1',dom_new);
        chk_dom(C_new.dom.out,sort(dom_new),sprintf('t=%d, row of M(s) only',t));
        assert_close(apply_op(C_new,{c}),map_fun(apply_op(C,{c}),names,a,b,'out'),tol,sprintf('t=%d, row of M(s) only',t));
    end
end

%% --------------------------------------------------------------------------
function case_empty_column()
% case_empty_column -- column 1 on s1, column 2 on s2, the blocks of
% column 2 removed: s2 keeps its place in the input space, from the stored
% fields, and must get its new domain from there
    rng(4);
    warning('off','sopvar:noncanonicalMultiplier');
    names = {'s1','s2'};
    doms = [0,1; -1,2];
    info = struct('vars_in_pool',{names},'dom_in_pool',doms,'sel_in',{{1,2}},'dims_in',[1;1],...
                  'vars_out_pool',{names(1)},'dom_out_pool',doms(1,:));
    for t=1:5
        C = rand_tensopmat(1,2,[],[],[0,1],1,0.6,info,'s','s',1,1,1);
        ops = C.ops;    ops(:,2) = {[]};    C.ops = ops;    C = initialize(C);
        if ~ismember('s2',C.vars.in) || any(C.depmat.in(2,:)==0 & strcmp(C.vars.in,'s2'))
            error("case_empty_column failed t=%d: setup: column 2 lost its input space.",t)
        end
        dom_new = rand_intervals(2);
        [a,b] = ab_of(doms,dom_new);
        C_new = scale_op(C,names,dom_new);
        dom_ref = sort([(doms(:,1)-a)./b,(doms(:,2)-a)./b],2);
        chk_dom(C_new.dom.in,dom_ref,sprintf('t=%d, dom.in',t));
        if ~isempty(C_new.ops{1,2}) || ~isequal(C_new.depmat,C.depmat) || ~isequal(C_new.dims,C.dims)
            error("case_empty_column failed t=%d: the empty column changed.",t)
        end
    end
end

%% --------------------------------------------------------------------------
function case_identity()
% case_identity -- the same intervals return the object
    rng(3);
    warning('off','sopvar:noncanonicalMultiplier');
    names = {'s1','s2','s3'};
    doms = [0,1; -1,2; 0.5,1.5];
    info = struct('vars_in_pool',{names(1:2)},'dom_in_pool',doms(1:2,:),...
                  'vars_out_pool',{names},'dom_out_pool',doms);
    C = rand_tensopmat(2,2,[],[],[0,1],0.7,0.6,info,'s','s','rand',1,1);
    vars_C = union(C.vars.out(:),C.vars.in(:));
    [~,idcs] = ismember(vars_C,names);
    [C_new,norm_fac] = scale_op(C,vars_C,doms(idcs,:));
    if ~isequal(C_new,C) || any(norm_fac.in~=1) || any(norm_fac.out~=1)
        error("case_identity failed: the same intervals changed the object.")
    end
end

%% ---- helpers --------------------------------------------------------------

function [args,a,b] = rand_spec(vars_P,names,doms,form)
% Random input to scale_op, and the change of variables s = a+b*sbar of
% each of names (a = 0, b = 1 if unchanged): 1 named variables (char or
% pvars), 2 all variables of the object in sorted order, 3 the default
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
