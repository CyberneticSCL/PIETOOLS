function Test_get_var_map()
% Test_get_var_map.m -- get_var_map (PIETOOLS sopvar/misc), the change of
% variables s_k = offset_k + scale_k*sbar_k mapping new intervals onto the
% current ones. One local function for each case:
%   case_intervals   random intervals, also reversed (d<c): the lower and
%                    upper limits map to c and d, sign(scale) = sign(d-c),
%                    dom_new sorted, the fields and their sizes
%   case_forms       one interval for all, the default [-1,1] (also for
%                    an empty domain), a char name, a string, no variables
%   case_identity    the same interval gives offset 0 and scale 1 exactly
%   case_map         a map as input: the same map for its own variables, the
%                    same rows for a subset in any order, offset 0 and
%                    scale 1 for variables it lacks (NaN intervals allowed
%                    there), maps without dom, dom_new, the two calls of
%                    scale_op (a map of some variables applied to all), and
%                    invalid maps
%   case_select      the forms of scale_op: names (char, string, cellstr,
%                    pvars, also names VARS lacks) with or without their
%                    intervals: the selected limits map to c and d, the
%                    others are unchanged, the same as the map of the
%                    selected variables applied to all; invalid ones
%   case_errors      invalid inputs, also affine expressions (not supported)
%
% The oracle is the definition of the map (where it sends the limits of
% the intervals), not the formulas of get_var_map.
%
% DJ (CC), 12/10/2026: Initial coding;
% DJ (CC), 12/10/2026: Without affine expressions (case_expressions
%                        deleted, now an error) and without case_scale_op
%                        (scale_op now calls get_var_map).
% DJ (CC), 12/10/2026: case_map, a map as input (the checks moved from
%                        scale_op to get_var_map).
% DJ (CC), 12/10/2026: case_select, the names of the variables to rescale
%                        as input (moved from scale_op to get_var_map).

cases = {@case_intervals, @case_forms, @case_identity, @case_map, @case_select, @case_errors};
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
    error('Test_get_var_map: %d of %d cases failed.',nfail,numel(cases));
end
fprintf('Test_get_var_map: all %d cases passed.\n',numel(cases));
end

%% --------------------------------------------------------------------------
function case_intervals()
% case_intervals -- random current and new intervals, 1 to 4 variables
    rng(1);
    nrev = 0;
    for t=1:200
        nvars = randi(4);
        vars = arrayfun(@(k) sprintf('s%d',k),randperm(9,nvars),'UniformOutput',false);
        dom = rand_intervals(nvars,false);
        dom_new = rand_intervals(nvars,true);
        var_map = get_var_map(vars,dom,dom_new);
        label = sprintf('t=%d',t);
        chk_fields(var_map,vars,dom,label);
        % offset + scale*c = alpha, offset + scale*d = beta
        chk_close(var_map.offset+var_map.scale.*dom_new(:,1),dom(:,1),[label,', lower limit']);
        chk_close(var_map.offset+var_map.scale.*dom_new(:,2),dom(:,2),[label,', upper limit']);
        if any(sign(var_map.scale)~=sign(dom_new(:,2)-dom_new(:,1)))
            error("case_intervals failed %s: the sign of scale is not that of d-c.",label)
        end
        if ~isequal(var_map.dom_new,sort(dom_new,2))
            error("case_intervals failed %s: dom_new is not the sorted new interval.",label)
        end
        nrev = nrev + any(dom_new(:,2)<dom_new(:,1));
    end
    if nrev<50
        error("case_intervals failed: setup: only %d draws with a reversed interval.",nrev)
    end
end

%% --------------------------------------------------------------------------
function case_forms()
% case_forms -- one interval for all, the defaults, names as char, string
    dom = [0,1; 2,5; -1,3];
    vars = {'s1','s2','s3'};
    ref = get_var_map(vars,dom,[-1,1;-1,1;-1,1]);
    chk_same(get_var_map(vars,dom,[-1,1]),ref,'one interval for all');
    chk_same(get_var_map(vars,dom),ref,'default');
    chk_same(get_var_map(vars,dom,[]),ref,'empty domain');
    chk_same(get_var_map(vars',dom,[-1,1]),ref,'names as a column');
    chk_same(get_var_map('s2',[2,5],[4,1]),get_var_map({'s2'},[2,5],[4,1]),'char name');
    chk_same(get_var_map("s2",[2,5],[4,1]),get_var_map({'s2'},[2,5],[4,1]),'string name');
    % No variables
    var_map = get_var_map({},zeros(0,2),[-1,1]);
    chk_fields(var_map,cell(1,0),zeros(0,2),'no variables');
    var_map = get_var_map({},[]);
    chk_fields(var_map,cell(1,0),zeros(0,2),'no variables, empty domain');
end

%% --------------------------------------------------------------------------
function case_identity()
% case_identity -- an unchanged interval gives offset 0, scale 1 exactly,
% also next to rescaled variables
    rng(3);
    for t=1:100
        nvars = randi(4);
        vars = arrayfun(@(k) sprintf('s%d',k),1:nvars,'UniformOutput',false);
        dom = rand_intervals(nvars,false);
        dom_new = rand_intervals(nvars,true);
        is_same = rand(nvars,1)<0.5;
        dom_new(is_same,:) = dom(is_same,:);
        var_map = get_var_map(vars,dom,dom_new);
        if any(var_map.offset(is_same)~=0) || any(var_map.scale(is_same)~=1) ...
                || ~isequal(var_map.dom_new(is_same,:),dom(is_same,:))
            error("case_identity failed t=%d: an unchanged interval does not give offset 0, scale 1.",t)
        end
    end
end

%% --------------------------------------------------------------------------
function case_map()
% case_map -- an existing map as input
    rng(6);
    for t=1:100
        nvars = randi(4);
        vars = arrayfun(@(k) sprintf('s%d',k),randperm(9,nvars),'UniformOutput',false);
        dom = rand_intervals(nvars,false);
        var_map = get_var_map(vars,dom,rand_intervals(nvars,true));
        label = sprintf('t=%d',t);
        % Its own variables: the same map, exactly
        chk_same(get_var_map(vars,dom,var_map),var_map,[label,', own variables']);
        % A subset in another order, and a variable z it lacks (NaN interval)
        perm = randperm(nvars,randi(nvars));
        vars_sub = [vars(perm),{'z'}];      dom_sub = [dom(perm,:);NaN,NaN];
        ref = struct('vars',{vars_sub},'dom',dom_sub,'dom_new',[var_map.dom_new(perm,:);NaN,NaN],...
                     'offset',[var_map.offset(perm);0],'scale',[var_map.scale(perm);1]);
        if ~isequaln(get_var_map(vars_sub,dom_sub,var_map),ref)
            error("case_map failed %s: the map of a subset differs from the rows of the map.",label)
        end
        % Without dom, dom_new: the same offset, scale, and dom_new the image
        % of dom; the map sends the new intervals onto the old ones
        var_map_bare = get_var_map(vars,dom,rmfield(var_map,{'dom','dom_new'}));
        if ~isequal(var_map_bare.offset,var_map.offset) || ~isequal(var_map_bare.scale,var_map.scale)
            error("case_map failed %s: offset or scale changed without dom, dom_new.",label)
        end
        chk_close(var_map_bare.dom_new,var_map.dom_new,[label,', dom_new without the field']);
        chk_close(sort(var_map_bare.offset+var_map_bare.scale.*var_map_bare.dom_new,2),dom,[label,', image of dom_new']);
        % The two calls of scale_op: a map of some variables, applied to all
        sel = randperm(nvars,randi(nvars));
        map_sel = get_var_map(vars(sel),dom(sel,:),rand_intervals(numel(sel),true));
        map_all = get_var_map(vars,dom,map_sel);
        is_sel = false(nvars,1);    is_sel(sel) = true;
        if ~isequal(map_all.offset(sel),map_sel.offset) || ~isequal(map_all.scale(sel),map_sel.scale) ...
                || ~isequal(map_all.dom_new(sel,:),map_sel.dom_new) || any(map_all.offset(~is_sel)~=0) ...
                || any(map_all.scale(~is_sel)~=1) || ~isequal(map_all.dom_new(~is_sel,:),dom(~is_sel,:))
            error("case_map failed %s: a map of some variables, applied to all, differs.",label)
        end
    end
    % Invalid maps; a wrong interval of a name not asked for is ignored
    vars = {'s1','s2'};     dom = [0,1;2,5];
    var_map = get_var_map(vars,dom,[1,-1;0,3]);
    chk_error(@() get_var_map(vars,dom,struct('vars',{vars},'offset',[0;0])),'map without scale');
    chk_error(@() get_var_map(vars,dom,struct('vars',{vars},'a',[0;0],'b',[1;1])),'map with the fields a, b');
    chk_error(@() get_var_map(vars,dom,[var_map,var_map]),'two maps');
    chk_error(@() get_var_map(vars,dom,setfield(var_map,'scale',[1;0])),'scale 0');
    chk_error(@() get_var_map(vars,dom,setfield(var_map,'offset',0)),'one offset for two names');
    chk_error(@() get_var_map(vars,dom,setfield(var_map,'vars',{'s1','s1'})),'repeated names in the map');
    chk_error(@() get_var_map(vars,[0,1;2,6],var_map),'map for another interval');
    chk_error(@() get_var_map(vars,dom,setfield(var_map,'dom_new',var_map.dom_new+0.1)),'new interval not given by offset, scale');
    chk_error(@() get_var_map(vars,dom,setfield(var_map,'dom',dom(1,:))),'dom of one row for two names');
    chk_error(@() get_var_map(vars,[0,1;NaN,NaN],var_map),'mapped variable without a finite interval');
    var_map = struct('vars',{{'s1','s3'}},'offset',[0;0],'scale',[2;1],'dom',[0,1;7,8]);
    chk_same(get_var_map({'s1'},[0,1],var_map),get_var_map({'s1'},[0,1],[0,0.5]),'wrong interval of a name not asked for');
end

%% --------------------------------------------------------------------------
function case_select()
% case_select -- the variables to rescale by name
    rng(7);
    vars = {'s1','s2','s3'};    dom = [0,1;2,5;-1,3];
    for t=1:50
        % A random selection in random order, with a name vars lacks
        sel = [{'z'},vars(randperm(3,randi(3)))];
        sel = sel(randperm(numel(sel)));
        dom_sel = rand_intervals(numel(sel),true);
        var_map = get_var_map(vars,dom,sel,dom_sel);
        label = sprintf('t=%d',t);
        chk_fields(var_map,vars,dom,label);
        [is_sel,idcs] = ismember(vars,sel);
        idcs = idcs(is_sel);
        chk_close(var_map.offset(is_sel)+var_map.scale(is_sel).*dom_sel(idcs,1),dom(is_sel,1),[label,', lower limit']);
        chk_close(var_map.offset(is_sel)+var_map.scale(is_sel).*dom_sel(idcs,2),dom(is_sel,2),[label,', upper limit']);
        if any(var_map.offset(~is_sel)~=0) || any(var_map.scale(~is_sel)~=1) || ~isequal(var_map.dom_new(~is_sel,:),dom(~is_sel,:))
            error("case_select failed %s: a variable not selected changed.",label)
        end
        % The same by pvars, and as the map of the selected variables
        chk_same(get_var_map(vars,dom,polynomial(sel(:)),dom_sel),var_map,[label,', pvars']);
        map_sel = get_var_map(vars(is_sel),dom(is_sel,:),dom_sel(idcs,:));
        chk_same(get_var_map(vars,dom,map_sel),var_map,[label,', as a map']);
    end
    % Defaults, strings, one interval for all, no names
    chk_same(get_var_map(vars,dom,'s2'),get_var_map(vars,dom,{'s2'},[-1,1]),'default interval');
    chk_same(get_var_map(vars,dom,"s2",[]),get_var_map(vars,dom,{'s2'},[-1,1]),'string, empty interval');
    chk_same(get_var_map(vars,dom,{'s3','s1'},[0,2]),get_var_map(vars,dom,{'s3','s1'},[0,2;0,2]),'one interval for two names');
    chk_same(get_var_map(vars,dom,{}),get_var_map(vars,dom,dom),'no names');
    % Invalid selections
    chk_error(@() get_var_map(vars,dom,{'s1','s1'},[0,1]),'repeated name');
    chk_error(@() get_var_map(vars,dom,{1},[0,1]),'not a name');
    chk_error(@() get_var_map(vars,dom,'s1',[0,1],5),'too many inputs');
    chk_error(@() get_var_map(vars,dom,get_var_map(vars,dom),[0,1]),'a map with intervals');
    chk_error(@() get_var_map(vars,dom,{'s1','s2'},[0,1;0,1;0,1]),'three intervals for two names');
    % A name vars lacks is ignored, its interval too
    chk_same(get_var_map(vars,dom,{'s1','z'},[0,1;1,1]),get_var_map(vars,dom,'s1',[0,1]),'interval of a name vars lacks');
end

%% --------------------------------------------------------------------------
function case_errors()
% case_errors -- invalid inputs
    pvar s1 s2
    dom = [0,1; 2,5];
    vars = {'s1','s2'};
    chk_error(@() get_var_map({1,2},dom,[-1,1]),'names not char');
    chk_error(@() get_var_map({'s1','s1'},dom,[-1,1]),'repeated name');
    chk_error(@() get_var_map(vars,[0,1],[-1,1]),'one row of dom for two names');
    chk_error(@() get_var_map(vars,[0,1,2;3,4,5],[-1,1]),'dom with three columns');
    chk_error(@() get_var_map(vars,[0,1;5,2],[-1,1]),'decreasing current interval');
    chk_error(@() get_var_map(vars,[0,1;2,Inf],[-1,1]),'infinite current interval');
    chk_error(@() get_var_map(vars,dom,[-1,1;-1,1;-1,1]),'three new intervals for two names');
    chk_error(@() get_var_map(vars,dom,[-1,1,2]),'three columns');
    chk_error(@() get_var_map(vars,dom,[1,1]),'new interval of length 0');
    chk_error(@() get_var_map(vars,dom,[0,Inf]),'infinite new interval');
    chk_error(@() get_var_map(vars,dom,[0,1i]),'complex new interval');
    chk_error(@() get_var_map(vars,dom,{0,1}),'cell new interval');
    chk_error(@() get_var_map(vars,dom,[2*s1-1;s2]),'affine expressions');
    % A pvar alone is a name, not an expression: s1 on [-1,1]
    chk_same(get_var_map({'s1'},[0,1],s1),get_var_map({'s1'},[0,1],'s1'),'a pvar as name');
end

%% ---- helpers --------------------------------------------------------------

function dom = rand_intervals(n,is_rev)
% n random intervals [c,c+len]; reversed to [c+len,c] at times if is_rev
c = 2*randn(n,1);
dom = [c,c+0.25+3*rand(n,1)];
if is_rev
    is_flip = rand(n,1)<0.4;
    dom(is_flip,:) = dom(is_flip,[2,1]);
end
end

function chk_fields(var_map,vars,dom,label)
% var_map has exactly the fields vars, dom, dom_new, offset, scale, of the
% right sizes, with vars and dom as given
nvars = numel(vars);
if ~isequal(fieldnames(var_map),{'vars';'dom';'dom_new';'offset';'scale'})
    error("failed %s: the fields are %s.",label,strjoin(fieldnames(var_map),', '))
end
if ~isequal(var_map.vars,reshape(vars,1,[])) || ~isequal(var_map.dom,dom) ...
        || ~isequal(size(var_map.dom_new),[nvars,2]) || ~isequal(size(var_map.offset),[nvars,1]) ...
        || ~isequal(size(var_map.scale),[nvars,1])
    error("failed %s: wrong vars, dom, or sizes of dom_new, offset, scale.",label)
end
end

function chk_close(X,Xref,label)
% X equals Xref up to rounding
if ~isequal(size(X),size(Xref)) || any(abs(X(:)-Xref(:))>1e-12*max(1,abs(Xref(:))))
    error("failed %s: %s, expected %s.",label,mat2str(X,6),mat2str(Xref,6))
end
end

function chk_same(A,B,label)
% The same var_map
if ~isequal(A,B)
    error("failed %s: the maps differ.",label)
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
