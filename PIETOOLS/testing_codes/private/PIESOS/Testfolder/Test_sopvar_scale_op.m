function Test_sopvar_scale_op()
% Test_sopvar_scale_op.m -- the method scale_op of 'sopvar' (PIETOOLS,
% sopvar/@sopvar/scale_op.m), which poses a PI operator on a new domain:
% P_new = V*P*inv(V), with (V*u)(sbar) = u(a+b*sbar) and s = a+b*sbar the
% change of variables mapping the new domain onto the old one (a, b are
% the fields offset, scale of var_map). One local function for each case:
%   case_random      random operators (random roles of s1,s2,s3: input
%                    only, output only, shared, or absent), rescaled in each
%                    input form: new intervals of some variables named by
%                    char or by pvars, one interval for all variables, one
%                    interval per variable in sorted order (intervals [c,d]
%                    with d<c, reflections, at times), and the default
%                    [-1,1]; the outputs norm_fac (norms measured by
%                    integration) and var_map
%   case_known       operators whose rescaled form follows by hand: Volterra
%                    operators (also reflected, by [d,c], and in two
%                    directions), a multiplier, a full integral (also
%                    reflected), a multiplier from R
%   case_input_forms the input forms give the operators they describe:
%                    sorted order with two inputs, pvars in any order, names
%                    P does not have, strings, the identity change, the
%                    default domain
%   case_adjoint     scale_op(P)' = prod_in|b|/prod_out|b| * scale_op(P'),
%                    = (norm_fac.out/norm_fac.in)^2 * scale_op(P')
%   case_products    scale_op(P*Q) = scale_op(P)*scale_op(Q)
%   case_var_map     the output var_map as input: the same outputs again,
%                    a map of all names applied to operators on some of
%                    them (any order, with or without dom, dom_new), and
%                    invalid maps
%   case_errors      invalid inputs
%   case_rescalePIE  agrees with rescalePIE (converters) on the
%                    'sopvar' blocks of the PIE of a 2D PDE, also when
%                    given the var_map of rescalePIE. Since 12/10
%                    rescalePIE calls scale_op, so this checks only the
%                    map it passes, not the operators
%
% The oracle is the definition, (P_new*ubar)(sbar) = (P*u)(a+b*sbar) for
% u(s) = ubar((s-a)/b), for random polynomials ubar: both sides computed by
% apply_sopvar (sopvar/misc) and substitution of polynomials, independent
% of scale_op. Needs rand_sopvar (PIETOOLS
% testing_codes/private/sopvar/Testfolder/sdopvar) on the path.
%
% DJ (CC), 12/10/2026: Initial coding;
% DJ (CC), 12/10/2026: Intervals [c,d] with d<c, the default domain, and
%                        the outputs norm_fac and var_map.
% DJ (CC), 12/10/2026: var_map as input (case_var_map, case_rescalePIE).
% DJ (CC), 12/10/2026: case_rescalePIE translates the fields offset, scale
%                        of rescalePIE_ND's var_map (get_var_map) to a, b.
% DJ (CC), 12/10/2026: scale_op uses get_var_map: fields offset, scale (no
%                        translation), no affine expressions (form 2 of
%                        rand_spec names the variables by pvars instead).
% DJ (CC), 12/10/2026: Note that case_rescalePIE no longer compares
%                        independent codes (rescalePIE_ND calls scale_op).
% DJ (CC), 12/10/2026: rescalePIE_ND renamed rescalePIE.

cases = {@case_random, @case_known, @case_input_forms, @case_adjoint, ...
         @case_products, @case_var_map, @case_errors, @case_rescalePIE};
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
    error('Test_sopvar_scale_op: %d of %d cases failed.',nfail,numel(cases));
end
fprintf('Test_sopvar_scale_op: all %d cases passed.\n',numel(cases));
end

%% --------------------------------------------------------------------------
function case_random()
% case_random -- random operators from L2^n[S3,S1] to L2^m[S2,S3], each of
% the five input forms
    tol = 1e-9;
    rng(1);
    warning('off','sopvar:noncanonicalMultiplier');
    names = {'s1','s2','s3'};
    doms = [0,1; -1,2; 0.5,1.5];
    nform = zeros(1,5);     nflip = zeros(1,5);      nshift = 0;    nnorm = 0;
    for t=1:250
        role = randi([0,3],1,3);
        P = rand_op(names,doms,role);
        form = 1+mod(t,5);
        [args,a,b] = rand_spec(P,names,doms,form);
        [P_new,norm_fac,var_map] = scale_op(P,args{:});
        label = sprintf('t=%d role=%s form=%d',t,mat2str(role),form);
        nnorm = nnorm + check_result(P,P_new,norm_fac,var_map,a,b,names,doms,tol,label);
        nform(form) = nform(form)+1;
        is_var = ismember(names,[P.vars.in(:);P.vars.out(:)])';
        nflip(form) = nflip(form) + any(b(is_var)<0 & role(is_var)'==3);
        nshift = nshift + any(a(is_var)~=0);
    end
    if any(nflip(1:4)<4) || nshift<50 || nnorm<40
        error("case_random failed: setup: only %s reflected shared variables per form, %d shifted operators, %d norms measured.",...
              mat2str(nflip),nshift,nnorm)
    end
    fprintf('case_random passed (%s operators per form, %s with a reflected shared variable, %d shifted, %d norms measured).\n',...
            mat2str(nform),mat2str(nflip),nshift,nnorm)
end

%% --------------------------------------------------------------------------
function case_known()
% case_known -- rescaled operators computed by hand
    tol = 1e-12;
    warning('off','sopvar:noncanonicalMultiplier');
    pvar s1 s2 s3
    v1 = struct('in',{{'s1'}},'out',{{'s1'}});
    d1 = struct('in',[0,1],'out',[0,1]);
    % int_0^s u on [0,1], on [0,2]: int_0^(sbar/2) u = 1/2*int_0^sbar ubar
    P = sopvar({0;1;0},v1,{0},{0},d1,[1,1]);
    Q = scale_op(P,'s1',[0,2]);
    chk_params(Q,{0;0.5;0},tol,'Volterra on [0,2]');
    chk_dom(Q.dom.in,[0,2],'Volterra on [0,2]');
    % sbar = 1-s: int_0^(1-sbar) u = int_sbar^1 ubar
    Q = scale_op(P,s1,[1,0]);
    chk_params(Q,{0;0;1},tol,'Volterra reflected');
    chk_dom(Q.dom.out,[0,1],'Volterra reflected');
    % The same by the interval [1,0]: 0 maps to 1 and 1 to 0
    chk_same(scale_op(P,'s1',[1,0]),Q,'Volterra reflected by [1,0]');
    % [3,1]: sbar = 3-2*s, int_0^((3-sbar)/2) u = 1/2*int_sbar^3 ubar
    [Q,norm_fac,var_map] = scale_op(P,'s1',[3,1]);
    chk_params(Q,{0;0;0.5},tol,'Volterra on [3,1]');
    chk_dom(Q.dom.in,[1,3],'Volterra on [3,1]');
    if abs(var_map.offset-1.5)>tol || abs(var_map.scale+0.5)>tol || abs(norm_fac.in-sqrt(2))>tol ...
            || abs(norm_fac.out-sqrt(2))>tol || ~isequal(var_map.dom_new,[1,3]) || ~isequal(var_map.dom,[0,1])
        error("case_known failed: Volterra on [3,1]: var_map or norm_fac is wrong.")
    end
    % s*u on [0,1], on [-1,1]: s = 1/2+sbar/2
    P = sopvar({1;0;0},v1,{1},{0},d1,[1,1]);
    Q = scale_op(P,'s1',[-1,1]);
    if ~isequal(Q.ZL{1}(:),[0;1])
        error("case_known failed: multiplier: ZL is %s, expected [0;1].",mat2str(Q.ZL{1}))
    end
    chk_params(Q,{[0.5;0.5];0;0},tol,'multiplier');
    % int_0^1 s2*u(s2) ds2 (s2 input only), s2 on [0,4]: 1/16*int sbar*ubar
    P = sopvar({1},struct('in',{{'s2'}},'out',{{}}),{},{1},...
               struct('in',[0,1],'out',zeros(0,2)),[1,1]);
    [Q,norm_fac] = scale_op(P,[0,4]);
    chk_params(Q,{1/16},tol,'full integral');
    chk_dom(Q.dom.in,[0,4],'full integral');
    if abs(norm_fac.in-2)>tol || norm_fac.out~=1
        error("case_known failed: full integral: norm_fac is %s, expected in 2, out 1.",mat2str([norm_fac.in,norm_fac.out]))
    end
    % On [4,0]: s = 1-sbar/4, int_0^1 s*u ds = 1/4*int_0^4 (1-sbar/4)*ubar
    Q = scale_op(P,[4,0]);
    if ~isequal(Q.ZR{1}(:),[0;1])
        error("case_known failed: full integral on [4,0]: ZR is %s, expected [0;1].",mat2str(Q.ZR{1}))
    end
    chk_params(Q,{[1/4,-1/16]},tol,'full integral on [4,0]');
    chk_dom(Q.dom.in,[0,4],'full integral on [4,0]');
    % s3^2*u from R (s3 output only), sbar = 2*s3: sbar^2/4*u on [2,4]
    P = sopvar({1},struct('in',{{}},'out',{{'s3'}}),{2},{},...
               struct('in',zeros(0,2),'out',[1,2]),[1,1]);
    Q = scale_op(P,s3,[2,4]);
    chk_params(Q,{0.25},tol,'multiplier from R');
    chk_dom(Q.dom.out,[2,4],'multiplier from R');
    % Two directions: int_0^s1 u(th,s2) dth, cell gamma = [2,1] (direction
    % 1 fastest). s1 on [0,3]: factor 1/3; s2 reflected: a multiplier
    % direction stays one
    v2 = struct('in',{{'s1','s2'}},'out',{{'s1','s2'}});
    d2 = struct('in',[0,1;0,1],'out',[0,1;0,1]);
    prm = num2cell(zeros(3,3));     prm{2,1} = 1;
    P = sopvar(prm,v2,{0,0},{0,0},d2,[1,1]);
    Q = scale_op(P,[s1;s2],[0,3;1,0]);          % sbar1 = 3*s1, sbar2 = 1-s2
    prm_ref = num2cell(zeros(3,3));     prm_ref{2,1} = 1/3;
    chk_params(Q,prm_ref,tol,'two directions, s2 multiplier');
    chk_dom(Q.dom.in,[0,3;0,1],'two directions, s2 multiplier');
    % gamma = [1,3] (int_s2^1 in s2), both reflected: gamma = [1,2]
    prm = num2cell(zeros(3,3));     prm{1,3} = 1;
    P = sopvar(prm,v2,{0,0},{0,0},d2,[1,1]);
    Q = scale_op(P,[s2;s1],[1,0;0,-1]);         % sbar2 = 1-s2, sbar1 = -s1
    prm_ref = num2cell(zeros(3,3));     prm_ref{1,2} = 1;
    chk_params(Q,prm_ref,tol,'two directions, both reflected');
    chk_dom(Q.dom.in,[-1,0;0,1],'two directions, both reflected');
end

%% --------------------------------------------------------------------------
function case_input_forms()
% case_input_forms -- one operator, s1 shared, s2 input only, s3 output
% only
    tol = 1e-9;
    rng(4);
    warning('off','sopvar:noncanonicalMultiplier');
    names = {'s1','s2','s3'};
    doms = [0,1; -1,2; 0.5,1.5];
    P = rand_op(names,doms,[3,1,2]);
    % Two inputs: one interval for all, and one per variable in sorted order
    [Q,norm_fac,var_map] = scale_op(P,[-1,1]);
    [a,b] = ab_of(doms,[-1,1;-1,1;-1,1]);
    check_result(P,Q,norm_fac,var_map,a,b,names,doms,tol,'one interval for all');
    dom_new = [0,2; 1,3; -2,2];
    [Q,norm_fac,var_map] = scale_op(P,dom_new);
    [a,b] = ab_of(doms,dom_new);
    check_result(P,Q,norm_fac,var_map,a,b,names,doms,tol,'sorted order');
    chk_dom(Q.dom.in,dom_new(1:2,:),'sorted order, input side');
    chk_dom(Q.dom.out,dom_new([3,1],:),'sorted order, output side');
    chk_same(scale_op(P,names,dom_new),Q,'names given');
    % pvars in any order
    pvar s1 s3
    [Q,norm_fac,var_map] = scale_op(P,[s3;s1],[-2,2;0,2]);
    chk_same(Q,scale_op(P,{'s1','s3'},[0,2;-2,2]),'pvars [s3;s1]');
    [a,b] = ab_of(doms,[0,2;doms(2,:);-2,2]);
    check_result(P,Q,norm_fac,var_map,a,b,names,doms,tol,'pvars [s3;s1]');
    % Default domain [-1,1]: all variables, named variables, an empty domain
    chk_same(scale_op(P),scale_op(P,[-1,1]),'default, all variables');
    chk_same(scale_op(P,[]),scale_op(P,[-1,1]),'empty domain, all variables');
    chk_same(scale_op(P,{'s3','s1'}),scale_op(P,{'s3','s1'},[-1,1]),'default, named');
    chk_same(scale_op(P,[s3;s1],[]),scale_op(P,{'s3','s1'},[-1,1]),'empty domain, named');
    % Reflections by intervals [d,c] and by a map sbar3 = 2-s3, sbar1 = 3-4*s1
    var_map = struct('vars',{{'s3','s1'}},'offset',[2;0.75],'scale',[-1;-0.25]);
    chk_same(scale_op(P,{'s3','s1'},[1.5,0.5;3,-1]),scale_op(P,var_map),'[d,c] and a map');
    % Names P does not have are ignored; strings
    chk_same(scale_op(P,{'s1','s9'},[0,2;5,6]),scale_op(P,'s1',[0,2]),'name not in P');
    pvar s9
    chk_same(scale_op(P,[s9;s1],[0,7;0,2]),scale_op(P,'s1',[0,2]),'pvar not in P');
    chk_same(scale_op(P,"s1",[0,2]),scale_op(P,'s1',[0,2]),'string');
    chk_same(scale_op(P,{},zeros(0,2)),P,'no variables');
    % The identity change returns P, with factors 1, offset 0 and scale 1
    chk_same(scale_op(P,'s2',doms(2,:)),P,'same interval');
    [Q,norm_fac,var_map] = scale_op(P,[s1;s3],doms([1,3],:));
    chk_same(Q,P,'same intervals, pvars');
    if ~isequal([norm_fac.in,norm_fac.out],[1,1]) || any(var_map.offset~=0) || any(var_map.scale~=1) ...
            || ~isequal(var_map.dom,doms) || ~isequal(var_map.dom_new,doms) || ~isequal(var_map.vars,names)
        error("case_input_forms failed same intervals: norm_fac or var_map is wrong.")
    end
    % One 1 x 2 interval for several named variables
    [Q,norm_fac,var_map] = scale_op(P,{'s3','s2'},[2,3]);
    [a,b] = ab_of(doms,[doms(1,:);2,3;2,3]);
    check_result(P,Q,norm_fac,var_map,a,b,names,doms,tol,'one interval, two names');
end

%% --------------------------------------------------------------------------
function case_adjoint()
% case_adjoint -- V*u has norm prod|b|^(-1/2)*||u||, so the adjoint of
% scale_op(P) is scale_op(P') times prod over vars.in of |b|, over that of
% vars.out
    tol = 1e-9;
    rng(5);
    warning('off','sopvar:noncanonicalMultiplier');
    names = {'s1','s2','s3'};
    doms = [0,1; -1,2; 0.5,1.5];
    for t=1:60
        role = randi([0,3],1,3);
        P = rand_op(names,doms,role);
        [args,a,b] = rand_spec(P,names,doms,1+mod(t,2));
        [Q,norm_fac] = scale_op(P,args{:});
        Qt = scale_op(P',args{:});
        [~,idcs_in] = ismember(P.vars.in,names);
        [~,idcs_out] = ismember(P.vars.out,names);
        fac = prod(abs(b(idcs_in)))/prod(abs(b(idcs_out)));
        v = rand_fun(Q.vars.out,Q.dims(1));
        label = sprintf('t=%d role=%s',t,mat2str(role));
        assert_close(apply_sopvar(Q',v),fac*apply_sopvar(Qt,v),tol,label);
        if abs((norm_fac.out/norm_fac.in)^2-fac)>tol*fac
            error("case_adjoint failed %s: (norm_fac.out/norm_fac.in)^2 = %g, expected %g.",label,(norm_fac.out/norm_fac.in)^2,fac)
        end
    end
end

%% --------------------------------------------------------------------------
function case_products()
% case_products -- Q: L2[vars_in] -> L2[vars_mid], P: L2[vars_mid] ->
% L2[vars_out], with the same change of variables of each name
    tol = 1e-8;
    rng(6);
    warning('off','sopvar:noncanonicalMultiplier');
    names = {'s1','s2','s3'};
    doms = [0,1; -1,2; 0.5,1.5];
    nrun = 0;   nskip = 0;
    for t=1:60
        role_Q = randi([0,3],1,3);
        Q = rand_op(names,doms,role_Q);
        % P takes the output space of Q as its input space
        role_P = randi([0,3],1,3);
        is_mid = ismember(names,Q.vars.out);
        role_P(is_mid & ~ismember(role_P,[1,3])) = 3;
        role_P(~is_mid & ismember(role_P,[1,3])) = 2;
        P = rand_op(names,doms,role_P,[randi(2),Q.dims(1)]);
        try
            PQ = P*Q;
        catch
            nskip = nskip+1;    % a composition mtimes does not support
            continue
        end
        [args,a,b] = rand_spec(PQ,names,doms,1+mod(t,2));
        % The same change of variables for every name, also those PQ lacks:
        % the images of the lower and upper limits, in this order (d<c for
        % a reflection)
        args = {names,[(doms(:,1)-a)./b,(doms(:,2)-a)./b]};
        label = sprintf('t=%d roles=%s,%s',t,mat2str(role_Q),mat2str(role_P));
        R1 = scale_op(PQ,args{:});
        R2 = scale_op(P,args{:})*scale_op(Q,args{:});
        ubar = rand_fun(Q.vars.in,Q.dims(2));
        assert_close(apply_sopvar(R2,ubar),apply_sopvar(R1,ubar),tol,label);
        nrun = nrun+1;
    end
    if nrun<40
        error("case_products failed: setup: only %d products (%d not supported by mtimes).",nrun,nskip)
    end
    fprintf('case_products passed (%d products, %d skipped).\n',nrun,nskip)
end

%% --------------------------------------------------------------------------
function case_var_map()
% case_var_map -- var_map of one call as input to another
    tol = 1e-9;
    rng(9);
    warning('off','sopvar:noncanonicalMultiplier');
    names = {'s1','s2','s3'};
    doms = [0,1; -1,2; 0.5,1.5];
    nflip = 0;
    for t=1:40
        % The map of a call applied to the same operator: the same outputs
        role = randi([0,3],1,3);
        P = rand_op(names,doms,role);
        args = rand_spec(P,names,doms,1+mod(t,5));
        [P1,norm_fac1,var_map1] = scale_op(P,args{:});
        [P2,norm_fac2,var_map2] = scale_op(P,var_map1);
        label = sprintf('t=%d role=%s',t,mat2str(role));
        chk_same(P2,P1,[label,', same operator']);
        if ~isequal(norm_fac2,norm_fac1) || ~isequal(var_map2,var_map1)
            error("case_var_map failed %s: norm_fac or var_map differs.",label)
        end
        % A map of all names (reflections at times), applied to an operator
        % on some of them, against the definition
        [a,b] = ab_of(doms,rand_intervals(3));
        dom_new = sort([(doms(:,1)-a)./b,(doms(:,2)-a)./b],2);
        var_map = struct('vars',{names},'dom',doms,'dom_new',dom_new,'offset',a,'scale',b);
        role = randi([0,3],1,3);
        P = rand_op(names,doms,role);
        [P1,norm_fac,var_map1] = scale_op(P,var_map);
        label = sprintf('t=%d role=%s, map of all names',t,mat2str(role));
        check_result(P,P1,norm_fac,var_map1,a,b,names,doms,tol,label);
        % ... in another order of the names, and without dom, dom_new
        perm = randperm(3);
        var_map_perm = struct('vars',{names(perm)},'offset',a(perm),'scale',b(perm));
        chk_same(scale_op(P,var_map_perm),P1,[label,', permuted, no domains']);
        is_var = ismember(names,[P.vars.in(:);P.vars.out(:)])';
        nflip = nflip + any(b(is_var)<0);
    end
    if nflip<10
        error("case_var_map failed: setup: only %d maps with a reflection.",nflip)
    end
    % Invalid maps; a wrong interval of a name P does not have is ignored
    P = rand_op(names,doms,[3,1,0]);
    [~,~,var_map] = scale_op(P,[2,4;-1,0]);
    chk_error(@() scale_op(P,struct('vars',{{'s1'}},'offset',0)),'map without scale');
    chk_error(@() scale_op(P,struct('vars',{{'s1'}},'a',0,'b',1)),'map with the fields a, b');
    chk_error(@() scale_op(P,struct('vars',{{'s1'}},'offset',0,'scale',0)),'scale = 0');
    chk_error(@() scale_op(P,struct('vars',{{'s1','s2'}},'offset',0,'scale',1)),'one offset, scale for two names');
    chk_error(@() scale_op(P,[var_map,var_map]),'two maps');
    vm = var_map;   vm.dom(1,:) = [2,5];
    chk_error(@() scale_op(P,vm),'map for another interval');
    vm = var_map;   vm.dom_new(2,:) = vm.dom_new(2,:)+0.1;
    chk_error(@() scale_op(P,vm),'new interval not given by a, b');
    vm = var_map;   vm.dom = vm.dom(1,:);
    chk_error(@() scale_op(P,vm),'dom of one row for two names');
    vm = struct('vars',{{'s1','s3'}},'offset',[0;0],'scale',[2;1],'dom',[0,1;7,8]);
    chk_same(scale_op(P,vm),scale_op(P,'s1',[0,0.5]),'wrong interval of a name P lacks');
end

%% --------------------------------------------------------------------------
function case_errors()
% case_errors -- invalid inputs
    warning('off','sopvar:noncanonicalMultiplier');
    pvar s1 s2
    names = {'s1','s2','s3'};
    doms = [0,1; -1,2; 0.5,1.5];
    rng(7);
    P = rand_op(names,doms,[3,1,0]);
    chk_error(@() scale_op(P,{0,1}),'two inputs, neither a domain nor names');
    chk_error(@() scale_op(P,[0,1;0,1;0,1]),'two inputs, three rows for two variables');
    chk_error(@() scale_op(P,{'s1','s1'},[0,1;0,2]),'repeated name');
    chk_error(@() scale_op(P,{'s1','s2'},[0,1;0,1;0,1]),'too many rows');
    chk_error(@() scale_op(P,'s1',[1,1]),'interval of length 0');
    chk_error(@() scale_op(P,{'s1','s2'},[0,1;2,2]),'second interval of length 0');
    chk_error(@() scale_op(P,'s1',[0,Inf]),'infinite interval');
    chk_error(@() scale_op(P,'s1',[0,1,2]),'three columns');
    chk_error(@() scale_op(P,s1,2*s1-1),'an expression for the new variable');
    chk_error(@() scale_op(P,[s1;s2],[2*s1;s2]),'expressions for the new variables');
    chk_error(@() scale_op(P,s1+s2,[0,1]),'not a pvar');
    chk_error(@() scale_op(P,{1},[0,1]),'not a name');
    chk_error(@() scale_op(P,'s1',{0,1}),'cell domain');
end

%% --------------------------------------------------------------------------
function case_rescalePIE()
% case_rescalePIE -- the 'sopvar' blocks of the operators of a 2D PIE, by
% rescalePIE and by scale_op (same change of variables)
    tol = 1e-8;
    rng(8);
    warning('off','sopvar:noncanonicalMultiplier');
    pvar s1 s2 t
    y = pde_var('state',1,[s1;s2],[2,5;-1,3]);
    PDE = [diff(y,t)==diff(y,s1,2)+diff(y,s2,2)+0.5*diff(y,s1)+s2*y;
           subs(y,s1,2)==0;    subs(y,s1,5)==0;
           subs(y,s2,-1)==0;   subs(y,s2,3)==0];
    PIE = convert(PDE,'silent');
    [PIE_new,var_map_PIE] = rescalePIE(PIE,[-1,1]);
    nblk = 0;
    for op = {'T','A'}
        blks = PIE.(op{1}).C;       blks_new = PIE_new.(op{1}).C;
        for k=1:numel(blks)
            if ~isa(blks{k},'sopvar')
                continue
            end
            [Q,~,var_map] = scale_op(blks{k},PIE.space.vars,[-1,1]);
            ubar = rand_fun(Q.vars.in,Q.dims(2));
            label = sprintf('%s block %d',op{1},k);
            assert_close(apply_sopvar(Q,ubar),apply_sopvar(blks_new{k},ubar),tol,label);
            chk_dom([Q.dom.in;Q.dom.out],[blks_new{k}.dom.in;blks_new{k}.dom.out],label);
            % The same change of variables as rescalePIE, variable by variable
            [is_var,idcs] = ismember(var_map.vars,var_map_PIE.vars);
            if ~all(is_var) || ~isequal(var_map.offset,var_map_PIE.offset(idcs)) || ~isequal(var_map.scale,var_map_PIE.scale(idcs)) ...
                    || ~isequal(var_map.dom,var_map_PIE.dom(idcs,:)) || ~isequal(var_map.dom_new,var_map_PIE.dom_new(idcs,:))
                error("case_rescalePIE failed %s: var_map differs from that of rescalePIE.",label)
            end
            % The map of rescalePIE as input gives the same operator
            chk_same(scale_op(blks{k},var_map_PIE),Q,[label,', var_map of rescalePIE']);
            nblk = nblk+1;
        end
    end
    if nblk<2
        error("case_rescalePIE failed: setup: only %d 'sopvar' blocks.",nblk)
    end
    fprintf('case_rescalePIE passed (%d blocks).\n',nblk)
end

%% ---- helpers --------------------------------------------------------------

function P = rand_op(names,doms,role,dims)
% Random 'sopvar' object with variable names{k} input only (role 1),
% output only (2), shared (3) or absent (0), on the interval doms(k,:)
vin = [names(role==3),names(role==1)];
vout = [names(role==2),names(role==3)];
[~,li] = ismember(vin,names);   [~,lo] = ismember(vout,names);
if nargin<4
    dims = randi(2,1,2);
end
dom = struct('in',doms(li,:),'out',doms(lo,:));
P = rand_sopvar(dims,struct('in',{vin},'out',{vout}),dom,2,0.6);
end

function [args,a,b] = rand_spec(P,names,doms,form)
% Random input to scale_op of the given form, and the change of variables
% s = a+b*sbar of each of names (3 x 1 arrays, a = 0, b = 1 if unchanged):
% 1 intervals of named variables (a 1 x 2 interval for all at times),
% 2 intervals of variables named by pvars, 3 one interval for all
% variables, 4 an interval per variable of P in sorted order, 5 the
% default [-1,1] (for all variables, named variables, or an empty domain).
% The intervals of forms 1-4 are reversed, [d,c], at times.
a = zeros(numel(names),1);      b = ones(numel(names),1);
vars_P = union(P.vars.out(:),P.vars.in(:));
switch form
    case 1
        sel = names(randperm(numel(names),randi(numel(names))));
        if rand<0.3
            dom_sel = rand_intervals(1);
            dom_sel_all = repmat(dom_sel,numel(sel),1);
        else
            dom_sel = rand_intervals(numel(sel));
            dom_sel_all = dom_sel;
        end
        args = {sel,dom_sel};
        [~,idcs] = ismember(sel,names);
        [a(idcs),b(idcs)] = ab_of(doms(idcs,:),dom_sel_all);
    case 2
        sel = names(randperm(numel(names),randi(numel(names))));
        dom_sel = rand_intervals(numel(sel));
        args = {polynomial(sel(:)),dom_sel};
        [~,idcs] = ismember(sel,names);
        [a(idcs),b(idcs)] = ab_of(doms(idcs,:),dom_sel);
    case 3
        dom_sel = rand_intervals(1);
        args = {dom_sel};
        [~,idcs] = ismember(vars_P,names);
        [a(idcs),b(idcs)] = ab_of(doms(idcs,:),repmat(dom_sel,numel(idcs),1));
    case 4
        dom_sel = rand_intervals(numel(vars_P));
        args = {dom_sel};
        [~,idcs] = ismember(vars_P,names);
        [a(idcs),b(idcs)] = ab_of(doms(idcs,:),dom_sel);
    case 5
        sel = names(randperm(numel(names),randi(numel(names))));
        switch randi(3)
            case 1
                args = {};      sel = vars_P;
            case 2
                args = {sel};
            case 3
                args = {polynomial(sel(:)),[]};
        end
        [~,idcs] = ismember(sel,names);
        [a(idcs),b(idcs)] = ab_of(doms(idcs,:),repmat([-1,1],numel(idcs),1));
end
end

function dom = rand_intervals(n)
% n random intervals [c,c+len], each reversed to [c+len,c] at times
c = 2*randn(n,1);
dom = [c,c+0.25+3*rand(n,1)];
is_rev = rand(n,1)<0.3;
dom(is_rev,:) = dom(is_rev,[2,1]);
end

function [a,b] = ab_of(dom_old,dom_new)
% s = a+b*sbar maps the first column of dom_new to the lower limit of
% dom_old, the second to the upper (b<0 for a reversed interval)
b = (dom_old(:,2)-dom_old(:,1))./(dom_new(:,2)-dom_new(:,1));
a = dom_old(:,1)-b.*dom_new(:,1);
end

function is_near = check_result(P,P_new,norm_fac,var_map,a,b,names,doms,tol,label)
% P_new against the definition, and its variables, dimensions, domain and
% parameter sizes; norm_fac against b, and against the norms measured by
% integration if is_near (all intervals within |s| <= 3); var_map against
% a, b
if ~isequal(P_new.vars,P.vars) || ~isequal(P_new.dims,P.dims)
    error("failed %s: the variables or dimensions changed.",label)
end
check_wellformed(P_new,label);
% New interval of each variable: sbar = (s-a)/b
for side = {'in','out'}
    [~,idcs] = ismember(P.vars.(side{1}),names);
    dom_ref = sort([(doms(idcs,1)-a(idcs))./b(idcs),(doms(idcs,2)-a(idcs))./b(idcs)],2);
    chk_dom(P_new.dom.(side{1}),dom_ref,[label,', dom.',side{1}]);
end
% var_map: each variable of P, in sorted order
vars_P = reshape(union(P.vars.out(:),P.vars.in(:)),1,[]);   % a row (union of 1 x 1 cells is one)
[~,idcs] = ismember(vars_P,names);
dom_ref = sort([(doms(idcs,1)-a(idcs))./b(idcs),(doms(idcs,2)-a(idcs))./b(idcs)],2);
is_ok = [isequal(var_map.vars,vars_P), ...
         isequal(size(var_map.offset),[numel(idcs),1]) && all(abs(var_map.offset-a(idcs))<=1e-12*max(1,abs(a(idcs)))), ...
         isequal(size(var_map.scale),[numel(idcs),1]) && all(abs(var_map.scale-b(idcs))<=1e-12*abs(b(idcs))), ...
         isequal(var_map.dom,doms(idcs,:))];
if ~all(is_ok)
    error("failed %s: var_map is wrong (vars, offset, scale, dom correct: %s): vars %s, offset %s, scale %s, dom %s; expected %s, %s, %s, %s.",...
          label,mat2str(is_ok),strjoin(var_map.vars,','),mat2str(var_map.offset',4),mat2str(var_map.scale',4),mat2str(var_map.dom),...
          strjoin(vars_P,','),mat2str(a(idcs)',4),mat2str(b(idcs)',4),mat2str(doms(idcs,:)))
end
chk_dom(var_map.dom_new,dom_ref,[label,', var_map.dom_new']);
% (P_new*ubar)(sbar) = (P*u)(a+b*sbar) for u(s) = ubar((s-a)/b)
ubar = rand_fun(P.vars.in,P.dims(2));
u = ubar;
for i=1:numel(P.vars.in)
    k = find(strcmp(names,P.vars.in{i}));
    s = polynomial(P.vars.in(i));
    u = subs(u,s,(s-a(k))/b(k));
end
y = apply_sopvar(P,u);
ybar = y;
for i=1:numel(P.vars.out)
    k = find(strcmp(names,P.vars.out{i}));
    s = polynomial(P.vars.out(i));
    ybar = subs(ybar,s,a(k)+b(k)*s);
end
assert_close(apply_sopvar(P_new,ubar),ybar,tol,label);
% norm_fac: prod |b_k|^(-1/2) over the variables of each side
[~,idcs_in] = ismember(P.vars.in,names);     [~,idcs_out] = ismember(P.vars.out,names);
fac_ref = [prod(abs(b(idcs_in)))^(-1/2), prod(abs(b(idcs_out)))^(-1/2)];
if any(abs([norm_fac.in,norm_fac.out]-fac_ref)>1e-12*fac_ref)
    error("failed %s: norm_fac is %s, expected %s.",label,mat2str([norm_fac.in,norm_fac.out]),mat2str(fac_ref))
end
% ... and as measured: ||V*u|| = norm_fac.in*||u||, ||V*y|| = norm_fac.out
% *||y||, for V*u = ubar on the new and u on the old domain, likewise y.
% Only if |a_k| + |b_k|*max|sbar_k| <= 3 for each variable: otherwise the
% expanded coefficients of y(a+b*sbar) cancel in the integral (errors of
% 4-9%, varying from run to run, for |a| up to 36)
is_near = all(abs(var_map.offset) + abs(var_map.scale).*max(abs(var_map.dom_new),[],2) <= 3);
if is_near
    chk_norm(ubar,u,P.vars.in,P_new.dom.in,P.dom.in,norm_fac.in,[label,', norm_fac.in']);
    chk_norm(ybar,y,P.vars.out,P_new.dom.out,P.dom.out,norm_fac.out,[label,', norm_fac.out']);
end
end

function chk_norm(fbar,f,vnames,dom_new,dom,fac,label)
% ||fbar||^2 on dom_new equals fac^2*||f||^2 on dom, in the variables vnames
nrm2_new = integ(fbar.'*fbar,vnames,dom_new);
nrm2 = integ(f.'*f,vnames,dom);
if abs(nrm2_new-fac^2*nrm2)>1e-8*max(1,abs(nrm2_new))
    error("failed %s: ||V*u||^2 = %.10g, factor^2*||u||^2 = %.10g, relative difference %.3e.",label,...
          nrm2_new,fac^2*nrm2,abs(nrm2_new-fac^2*nrm2)/max(1,abs(nrm2_new)))
end
end

function r = integ(p,vars,dom)
% Integral of the polynomial p over the box dom in the (named) variables vars
for i=1:numel(vars)
    p = int(p,polynomial(vars(i)),dom(i,1),dom(i,2));
end
r = double(p);
end

function check_wellformed(P,label)
% Every parameter is [] or 0, or of size [dims(1)*nL, dims(2)*nR]
nL = prod([cellfun(@numel,P.ZL),1]);        nR = prod([cellfun(@numel,P.ZR),1]);
for k=1:numel(P.params)
    Pk = P.params{k};
    if ~(numel(Pk)<=1 && nnz(Pk)==0) && ~isequal(size(Pk),[P.dims(1)*nL,P.dims(2)*nR])
        error("failed %s: parameter %d has size %s, expected %s.",label,k,mat2str(size(Pk)),mat2str([P.dims(1)*nL,P.dims(2)*nR]))
    end
end
end

function chk_params(Q,prm_ref,tol,label)
% The parameters of Q equal prm_ref (a zero cell may be [], 0, or zeros)
if ~isequal(size(Q.params),size(prm_ref))
    error("case_known failed %s: %s parameters, expected %s.",label,mat2str(size(Q.params)),mat2str(size(prm_ref)))
end
for k=1:numel(prm_ref)
    Qk = full(Q.params{k});     Rk = full(prm_ref{k});
    if nnz(Rk)==0
        is_ok = nnz(Qk)==0;
    else
        is_ok = isequal(size(Qk),size(Rk)) && max(abs(Qk(:)-Rk(:)))<=tol;
    end
    if ~is_ok
        error("case_known failed %s: parameter %d is %s, expected %s.",label,k,mat2str(Qk),mat2str(Rk))
    end
end
end

function chk_dom(dom,dom_ref,label)
% Domains equal up to rounding
if ~isequal(size(dom),size(dom_ref)) || any(abs(dom(:)-dom_ref(:))>1e-12*max(1,abs(dom_ref(:))))
    error("failed %s: domain %s, expected %s.",label,mat2str(dom),mat2str(dom_ref))
end
end

function chk_same(P,Q,label)
% Same operator data
if ~isequal(P.vars,Q.vars) || ~isequal(P.dom,Q.dom) || ~isequal(P.dims,Q.dims) ...
        || ~isequal(P.ZL,Q.ZL) || ~isequal(P.ZR,Q.ZR) || ~isequal(P.params,Q.params)
    error("failed %s: the operators differ.",label)
end
end

function chk_error(fun,label)
% fun must throw an error
try
    fun();
catch
    return
end
error("case_errors failed %s: no error was thrown.",label)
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
