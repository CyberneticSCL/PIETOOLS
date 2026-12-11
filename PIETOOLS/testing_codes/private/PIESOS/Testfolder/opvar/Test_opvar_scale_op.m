function Test_opvar_scale_op()
% Test_opvar_scale_op.m -- the method scale_op of 'opvar' (PIETOOLS,
% sopvar/@opvar/scale_op.m), which poses a container of PI operators on a
% new domain, P_new = V*P*inv(V) with (V*u)(sbar) = u(a+b*sbar), block by
% block. One local function for each case:
%   case_random     random containers (rand_opvar: spaces random subsets of
%                   s1, s2, s3, also finite-dimensional ones, zero blocks),
%                   in each input form (named variables by char or pvars,
%                   all variables, the default, a map), intervals reversed
%                   at times: every block against the definition, zero
%                   blocks, the registry, spaces, dimensions and domain of
%                   the container (also as derived again by the
%                   constructor), norm_fac per space, var_map
%   case_products   scale_op(A*B) = scale_op(A)*scale_op(B), block by block
%   case_identity   unchanged intervals, or only names the container lacks,
%                   return the container itself
%
% The oracle is the definition, (P_new*ubar)(sbar) = (P*u)(a+b*sbar) for
% u(s) = ubar((s-a)/b), per block by apply_sopvar (sopvar/misc). Needs
% rand_opvar and rand_sopvar (PIETOOLS testing_codes/private/sopvar/
% Testfolder, and its sdopvar subfolder) on the path.
%
% DJ (CC), 12/10/2026: Initial coding;

cases = {@case_random, @case_products, @case_identity};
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
    error('Test_opvar_scale_op: %d of %d cases failed.',nfail,numel(cases));
end
fprintf('Test_opvar_scale_op: all %d cases passed.\n',numel(cases));
end

%% --------------------------------------------------------------------------
function case_random()
% case_random -- random containers, each input form
    tol = 1e-9;
    rng(1);
    warning('off','sopvar:noncanonicalMultiplier');
    names = {'s1','s2','s3'};
    doms = [0,1; -1,2; 0.5,1.5];
    nblk = 0;   nzero = 0;  nflip = 0;  nform = zeros(1,4);
    for t=1:60
        P = rand_container(names,doms,randi(3),randi(3));
        form = 1+mod(t,4);
        [args,a,b] = rand_spec(P.vars,names,doms,form);
        [P_new,norm_fac,var_map] = scale_op(P,args{:});
        label = sprintf('t=%d form=%d',t,form);
        nform(form) = nform(form)+1;
        % The container: registry, spaces, dimensions, domain, zero blocks
        if ~isa(P_new,'opvar') || ~isequal(P_new.vars,P.vars) || ~isequal(P_new.space_in,P.space_in) ...
                || ~isequal(P_new.space_out,P.space_out) || ~isequal(P_new.dim_in,P.dim_in) || ~isequal(P_new.dim_out,P.dim_out)
            error("case_random failed %s: the registry, spaces or dimensions changed.",label)
        end
        [~,idcs] = ismember(P.vars,names);
        dom_ref = sort([(doms(idcs,1)-a(idcs))./b(idcs),(doms(idcs,2)-a(idcs))./b(idcs)],2);
        chk_dom(P_new.dom,dom_ref,[label,', domain']);
        % The blocks: zero ones stay zero, the others against the definition
        for k=1:numel(P.C)
            if isempty(P.C{k})
                if ~isempty(P_new.C{k})
                    error("case_random failed %s: zero block %d is no longer zero.",label,k)
                end
                nzero = nzero+1;
                continue
            end
            check_block(P.C{k},P_new.C{k},a,b,names,tol,sprintf('%s, block %d',label,k));
            nblk = nblk+1;
        end
        % The constructor derives and validates the same metadata
        Q = opvar(P_new.C);
        if ~isequal(Q.vars,P_new.vars) || ~isequal(Q.dom,P_new.dom)
            error("case_random failed %s: the blocks and the domain of the container disagree.",label)
        end
        % norm_fac: prod |b_k|^(-1/2) over the variables of each space
        bP = reshape(abs(b(idcs)),1,[]);
        fac_in = prod(bP.^P.space_in,2).^(-1/2);   fac_out = prod(bP.^P.space_out,2).^(-1/2);
        if ~isequal(size(norm_fac.in),size(fac_in)) || ~isequal(size(norm_fac.out),size(fac_out)) ...
                || any(abs(norm_fac.in-fac_in)>1e-12*fac_in) || any(abs(norm_fac.out-fac_out)>1e-12*fac_out)
            error("case_random failed %s: norm_fac is wrong.",label)
        end
        % var_map: the registry, with the map of each variable
        if ~isequal(var_map.vars,P.vars) || any(abs(var_map.offset-a(idcs))>1e-12*max(1,abs(a(idcs)))) ...
                || any(abs(var_map.scale-b(idcs))>1e-12*abs(b(idcs)))
            error("case_random failed %s: var_map is wrong.",label)
        end
        nflip = nflip + any(b(idcs)<0);
    end
    if nblk<100 || nzero<10 || nflip<10
        error("case_random failed: setup: %d blocks, %d zero blocks, %d containers with a reflection.",nblk,nzero,nflip)
    end
    fprintf('case_random passed (%s containers per form, %d blocks, %d zero blocks, %d with a reflection).\n',...
            mat2str(nform),nblk,nzero,nflip)
end

%% --------------------------------------------------------------------------
function case_products()
% case_products -- A: inner spaces -> outer, B: input spaces -> inner, the
% same change of variables of every name
    tol = 1e-8;
    rng(2);
    warning('off','sopvar:noncanonicalMultiplier');
    names = {'s1','s2','s3'};
    doms = [0,1; -1,2; 0.5,1.5];
    nrun = 0;   nskip = 0;
    for t=1:20
        [B,spaces_B] = rand_container(names,doms,randi(2),randi(2));
        A = rand_container(names,doms,randi(2),[],spaces_B);
        try
            AB = A*B;
        catch
            nskip = nskip+1;        % a product the container does not support
            continue
        end
        [args,a,b] = rand_spec(names,names,doms,1);
        args = {names,[(doms(:,1)-a)./b,(doms(:,2)-a)./b]};     % all names
        R1 = scale_op(AB,args{:});
        R2 = scale_op(A,args{:})*scale_op(B,args{:});
        for k=1:numel(R1.C)
            [i,j] = ind2sub(size(R1.C),k);
            vars_in = R1.vars(R1.space_in(j,:));
            ubar = rand_fun(vars_in,R1.dim_in(j));
            Y1 = apply_block(R1.C{k},ubar,R1.dim_out(i));
            Y2 = apply_block(R2.C{k},ubar,R2.dim_out(i));
            assert_close(Y1,Y2,tol,sprintf('case_products t=%d block %d',t,k));
        end
        nrun = nrun+1;
    end
    if nrun<10
        error("case_products failed: setup: only %d products (%d skipped).",nrun,nskip)
    end
    fprintf('case_products passed (%d products, %d skipped).\n',nrun,nskip)
end

%% --------------------------------------------------------------------------
function case_identity()
% case_identity -- the same intervals, or names the container lacks
    rng(3);
    warning('off','sopvar:noncanonicalMultiplier');
    names = {'s1','s2','s3'};
    doms = [0,1; -1,2; 0.5,1.5];
    P = rand_container(names,doms,2,2);
    [P_new,norm_fac] = scale_op(P,P.vars,P.dom);
    if ~isequal(P_new,P) || any(norm_fac.in~=1) || any(norm_fac.out~=1)
        error("case_identity failed: the same intervals changed the container.")
    end
    if ~isequal(scale_op(P,{'z1','z2'},[0,2;1,3]),P)
        error("case_identity failed: names the container lacks changed it.")
    end
end

%% ---- helpers --------------------------------------------------------------

function [P,spaces] = rand_container(names,doms,M,N,spaces_in)
% Random M x N container on random subsets of names (also empty: R^n),
% with zero blocks; spaces_in (optional) fixes the input spaces and
% dimensions to the output side of another container
pick = @(n) arrayfun(@(i) names(rand(1,numel(names))<0.5),1:n,'UniformOutput',false);
spaces = struct('out',{pick(M)},'in',{{}},'vars',{names});
dims = struct('out',randi(2,M,1),'in',[]);
if nargin>=5
    spaces.in = spaces_in.out;      dims.in = spaces_in.dims_out;
    N = numel(spaces.in);
else
    spaces.in = pick(N);            dims.in = randi(2,N,1);
end
occ = rand(M,N)<0.7;
for i=find(~any(occ,2))'
    occ(i,randi(N)) = true;
end
for j=find(~any(occ,1))
    occ(randi(M),j) = true;
end
P = rand_opvar(spaces,dims,doms,2,0.5,occ);
spaces.dims_out = dims.out;
end

function [args,a,b] = rand_spec(vars_P,names,doms,form)
% Random input to scale_op, and the change of variables s = a+b*sbar of
% each of names (a = 0, b = 1 if unchanged): 1 named variables (char or
% pvars), 2 all variables of the container in its order, 3 the default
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

function check_block(Pb,Pb_new,a,b,names,tol,label)
% (Pb_new*ubar)(sbar) = (Pb*u)(a+b*sbar) for u(s) = ubar((s-a)/b)
if ~isa(Pb_new,'sopvar') || ~isequal(Pb_new.vars,Pb.vars) || ~isequal(Pb_new.dims,Pb.dims)
    error("failed %s: the block is not a 'sopvar' of the same variables and dimensions.",label)
end
ubar = rand_fun(Pb.vars.in,Pb.dims(2));
u = map_fun(ubar,names,a,b,'in');
assert_close(apply_sopvar(Pb_new,ubar),map_fun(apply_sopvar(Pb,u),names,a,b,'out'),tol,label);
end

function Y = apply_block(Pb,u,m)
% Pb*u, also for a zero block [] (m rows)
if isempty(Pb)
    Y = polynomial(zeros(m,size(u,2)));
else
    Y = apply_sopvar(Pb,u);
end
end

function f = map_fun(f,names,a,b,side)
% side 'in': f((s-a)/b); side 'out': f(a+b*s), for each variable of f
% named as one of names
f = polynomial(f);
for i=1:numel(f.varname)
    k = find(strcmp(names,f.varname{i}));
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
