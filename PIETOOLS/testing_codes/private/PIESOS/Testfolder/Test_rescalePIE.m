function Test_rescalePIE()
% Test_rescalePIE.m -- rescalePIE (PIETOOLS converters/operator_converters),
% which poses a PIE ('pie_struct' or
% 'npie_struct') on a new domain by the change of variables
% s_k = offset_k + scale_k*sbar_k, an interval [c,d] with d<c reversing
% s_k. One local function for each case:
%   case_identity      the current domain, and the default [-1,1] for a PIE
%                      on [-1,1], return the PIE itself
%   case_linear_1D     a linear PDE on [2,5] with an ODE state, a
%                      disturbance in a BC and an output, and a transport
%                      PDE (PIE state u_s), posed on [-1,1], [0.5,3],
%                      [1,-1] (reversed) and [3,0] (reversed)
%   case_nonlinear_1D  a nonlinear PDE on [2,5], on [-1,1] and [1,-1]
%   case_2D            a 2D PDE on [0,1]x[0,2], on [-1,1]^2 and with s1
%                      reversed
%   case_loc           the evaluations pde2pie.x.loc of delayed boundary
%                      values against their meaning
%   case_errors        invalid inputs
%
% The oracle is the PIE of the PDE posed in the new variables,
% v(sbar) = u(offset + scale*sbar), converted directly. A component of the
% PIE state with derivative orders n_k (pde2pie.diff) is that of v divided
% by D = prod_k scale_k^n_k, so each operator of rescalePIE(PIE) equals
% that of the PIE of v with its input components multiplied by D, and
% pde2pie.C with its output components divided by D (D = (-1)^n_k for a
% reversal of [0,1]). Operators are compared on random polynomials,
% through apply_sopvar (sopvar/misc) and apply_poly, independent of
% scale_op; the other fields of pde2pie by isequal. Since the PDE of v
% follows from the chain rule by hand, the oracle does not use the code
% under test.
%
% DJ (CC), 12/10/2026: Initial coding;

cases = {@case_identity, @case_linear_1D, @case_nonlinear_1D, @case_2D, ...
         @case_loc, @case_errors};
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
    error('Test_rescalePIE: %d of %d cases failed.',nfail,numel(cases));
end
fprintf('Test_rescalePIE: all %d cases passed.\n',numel(cases));
end

%% --------------------------------------------------------------------------
function case_identity()
% case_identity -- the domain of the PIE as new domain, and the default
% [-1,1] for a PIE on [-1,1]: the PIE itself, the identity map
    PIE = convert(pde_1D(2,5,0,1),'silent');
    [PIE_new,var_map] = rescalePIE(PIE,[2,5]);
    if ~isequal(PIE_new,PIE) || any(var_map.offset~=0) || any(var_map.scale~=1)
        error("case_identity failed: the domain [2,5] of the PIE changed it.")
    end
    PIE = convert(pde_1D(-1,1,0,1),'silent');
    if ~isequal(rescalePIE(PIE),PIE)
        error("case_identity failed: the default [-1,1] changed a PIE on [-1,1].")
    end
end

%% --------------------------------------------------------------------------
function case_linear_1D()
% case_linear_1D -- a linear PDE on [2,5] (ODE state, disturbance in a BC,
% output), and a transport PDE (PIE state u_s, so the sign of a reversal
% enters), on new intervals, two of them reversed
    rng(11);
    PIE = convert(pde_1D(2,5,0,1),'silent');
    PIE_tr = convert(pde_transport(2,5,0,1),'silent');
    for dom_new = {[-1,1],[0.5,3],[1,-1],[3,0]}
        [a,b] = map_of([2,5],dom_new{1});
        label = sprintf('dom_new %s',mat2str(dom_new{1}));
        PIE_v = convert(pde_1D(dom_new{1}(1),dom_new{1}(2),a,b),'silent');
        chk_pie(rescalePIE(PIE,dom_new{1}),PIE_v,b,label);
        PIE_v = convert(pde_transport(dom_new{1}(1),dom_new{1}(2),a,b),'silent');
        chk_pie(rescalePIE(PIE_tr,dom_new{1}),PIE_v,b,[label,', transport']);
    end
    if ~isequal(PIE_tr.pde2pie.x.diff,1)
        error("case_linear_1D failed: setup: the transport PIE state is not u_s.")
    end
end

%% --------------------------------------------------------------------------
function case_nonlinear_1D()
% case_nonlinear_1D -- a nonlinear PDE on [2,5] ('npie_struct'), on
% [-1,1] and reversed on [1,-1]
    rng(12);
    PIE = convert(pde_nonlinear(2,5,0,1),'silent');
    if ~isa(PIE,'npie_struct')
        error("case_nonlinear_1D failed: setup: the PIE is a '%s'.",class(PIE))
    end
    for dom_new = {[-1,1],[1,-1]}
        [a,b] = map_of([2,5],dom_new{1});
        PIE_v = convert(pde_nonlinear(dom_new{1}(1),dom_new{1}(2),a,b),'silent');
        chk_pie(rescalePIE(PIE,dom_new{1}),PIE_v,b,sprintf('dom_new %s',mat2str(dom_new{1})));
    end
end

%% --------------------------------------------------------------------------
function case_2D()
% case_2D -- a 2D PDE on [0,1]x[0,2], on [-1,1]^2 and with s1 reversed and
% scaled
    rng(13);
    dom = [0,1;0,2];
    PIE = convert(pde_2D(dom,[0;0],[1;1]),'silent');
    for dom_new = {[-1,1;-1,1],[1,-1;0,1]}
        [a1,b1] = map_of(dom(1,:),dom_new{1}(1,:));
        [a2,b2] = map_of(dom(2,:),dom_new{1}(2,:));
        PIE_v = convert(pde_2D(dom_new{1},[a1;a2],[b1;b2]),'silent');
        chk_pie(rescalePIE(PIE,dom_new{1}),PIE_v,[b1;b2],sprintf('dom_new %s',mat2str(dom_new{1})));
    end
end

%% --------------------------------------------------------------------------
function case_loc()
% case_loc -- pde2pie.x.loc(i,k) is -1 or 1 for an evaluation at the lower
% or upper limit of s_k (print_convert_summary reads it so). For a delayed
% boundary value u(t-1,pos) the history block has such an evaluation; after
% rescaling, the point it reads, mapped back by offset + scale*sbar, must be
% the point it read before, also for a reversed variable
    pvar s t
    u = pde_var(s,[0,1]);
    for pos = [0,1]
        PDE = [diff(u,t)==diff(u,s,2)+0.5*subs(subs(u,s,pos),t,t-1);
               subs(u,s,0)==0;    subs(diff(u,s),s,1)==0];
        PIE = convert(PDE,'silent');
        loc = PIE.pde2pie.x.loc;
        [ridcs,kidcs] = find(loc);
        if isempty(ridcs)
            error("case_loc failed: setup: no evaluation at a boundary.")
        end
        for dom_new = {[1,-1],[-1,1],[0,2],[3,0.5]}
            [PIE_new,var_map] = rescalePIE(PIE,dom_new{1});
            loc_new = PIE_new.pde2pie.x.loc;
            for m=1:numel(ridcs)
                r = ridcs(m);   k = kidcs(m);
                pt = PIE.space.dom(k,1+(loc(r,k)==1));
                pt_new = var_map.offset(k) + var_map.scale(k)*PIE_new.space.dom(k,1+(loc_new(r,k)==1));
                if ~isequal(loc_new~=0,loc~=0) || abs(pt_new-pt)>1e-12
                    error("case_loc failed: u(t-1,%d), dom_new %s: loc %s became %s, reading %g instead of %g.",...
                          pos,mat2str(dom_new{1}),mat2str(loc),mat2str(loc_new),pt_new,pt)
                end
            end
        end
    end
end

%% --------------------------------------------------------------------------
function case_errors()
% case_errors -- invalid inputs are errors
    PIE = convert(pde_1D(2,5,0,1),'silent');
    chk_error(@() rescalePIE(struct('T',1)),'a struct');
    chk_error(@() rescalePIE(PIE,[1,2;3,4]),'two intervals for one variable');
    chk_error(@() rescalePIE(PIE,[1,1]),'a degenerate interval');
    chk_error(@() rescalePIE(PIE,[0,Inf]),'an infinite interval');
end

%% --------------------------------------------------------------------------
function PDE = pde_1D(c,d,a,b)
% The linear PDE of the test in the variable sbar of s = a + b*sbar, on
% sort([c,d]), c and d the images of the lower and upper limits of s:
%   x_t = -x + int s u ds,
%   u_t = u_ss + 2u_s + s u + (1+s)x,  u(lower) = 0,  u_s(upper) = w,
%   z   = int s^2 u ds + u(upper),
% with u_s = v_sbar/b, ds = |b| dsbar (a=0, b=1 gives the PDE in s)
pvar s t
dom = sort([c,d]);
v = pde_var(s,dom);     x = pde_var('state',1,[],[]);
w = pde_var('in');      z = pde_var('out',1);
S = a+b*s;
PDE = [diff(x,t)==-x+abs(b)*int(S*v,s,dom);
       diff(v,t)==(1/b^2)*diff(v,s,2)+(2/b)*diff(v,s)+S*v+(1+S)*x;
       subs(v,s,c)==0;     subs(diff(v,s),s,d)==b*w;
       z==abs(b)*int(S^2*v,s,dom)+subs(v,s,d)];
end

function PDE = pde_transport(c,d,a,b)
% u_t = -u_s + s u, u(lower) = 0, in the variable sbar of s = a + b*sbar,
% as pde_1D
pvar s t
v = pde_var(s,sort([c,d]));
PDE = [diff(v,t)==-(1/b)*diff(v,s)+(a+b*s)*v;
       subs(v,s,c)==0];
end

function PDE = pde_nonlinear(c,d,a,b)
% u_t = u_ss + 0.5u - u^3 + u u_s + s u^2, u(lower) = 0, u_s(upper) = 0, in
% the variable sbar of s = a + b*sbar, as pde_1D
pvar s t
q = pde_var(s,sort([c,d]));
S = a+b*s;
PDE = [diff(q,t)==(1/b^2)*diff(q,s,2)+0.5*q-q^3+(1/b)*q*diff(q,s)+S*q^2;
       subs(q,s,c)==0;     subs(diff(q,s),s,d)==0];
end

function PDE = pde_2D(dom_new,a,b)
% u_t = u_s1s1 + u_s2s2 + u_s1 + s1 u, u = 0 at the lower limit of s1 and
% both limits of s2, u_s1 = 0 at the upper limit of s1, in the variables
% sbar of s_k = a(k) + b(k)*sbar_k; row k of dom_new the images [c,d] of
% the lower and upper limits of s_k
pvar s1 s2 t
y = pde_var('state',1,[s1;s2],sort(dom_new,2));
PDE = [diff(y,t)==(1/b(1)^2)*diff(y,s1,2)+(1/b(2)^2)*diff(y,s2,2)+(1/b(1))*diff(y,s1)+(a(1)+b(1)*s1)*y;
       subs(y,s1,dom_new(1,1))==0;     subs(diff(y,s1),s1,dom_new(1,2))==0;
       subs(y,s2,dom_new(2,1))==0;     subs(y,s2,dom_new(2,2))==0];
end

function [a,b] = map_of(dom,dom_new)
% s = a + b*sbar maps dom_new(1) to dom(1) and dom_new(2) to dom(2)
b = (dom(2)-dom(1))/(dom_new(2)-dom_new(1));
a = dom(1)-b*dom_new(1);
end

%% --------------------------------------------------------------------------
function chk_pie(A,B,scale,label)
% The PIE A = rescalePIE(PIE) against the PIE B of the PDE in the new
% variables: operators on random polynomials, the inputs of B multiplied by
% D = prod_k scale_k^n_k per component (outputs divided, for pde2pie.C);
% the other fields of pde2pie, and the domain, equal
tol = 1e-9;
if ~isequal(class(A),class(B))
    error("failed %s: class %s, expected %s.",label,class(A),class(B))
elseif any(abs(A.space.dom(:)-B.space.dom(:))>1e-12)
    error("failed %s: domain %s, expected %s.",label,mat2str(A.space.dom),mat2str(B.space.dom))
end
scale = reshape(scale,1,[]);
D = struct();
for obj = {'x','w','u'}
    D.(obj{1}) = prod(scale.^B.pde2pie.(obj{1}).diff,2);
end
xvals = {};     xvals_B = {};
if isa(A,'npie_struct')
    X = A.x;
    xvals = cell(numel(X.varname),1);   xvals_B = xvals;
    for i=1:numel(xvals)
        xvals{i} = rand_fun(X.vars.in(logical(X.depmat.in(i,:))),X.dims.in(i));
        xvals_B{i} = D.x(i)*xvals{i};
    end
end
ops = intersect({'T','Tw','Tu','A','f','Bw','Bu','Cz','gz','Dzw','Dzu','Cy','gy','Dyw','Dyu','K','Kw','Ku'},properties(A));
side = struct('T','x','A','x','f','x','Cz','x','gz','x','Cy','x','gy','x','K','x', ...
              'Tw','w','Bw','w','Dzw','w','Dyw','w','Kw','w','Tu','u','Bu','u','Dzu','u','Dyu','u','Ku','u');
for k=1:numel(ops)
    chk_op(A.(ops{k}),B.(ops{k}),A,B,D.(side.(ops{k})),[],xvals,xvals_B,tol,[label,', ',ops{k}]);
end
side_p2p = struct('T','x','Tw','w','Tu','u','W','w','U','u');
for f = fieldnames(A.pie2pde)'
    D_in = [];
    if isfield(side_p2p,f{1}), D_in = D.(side_p2p.(f{1})); end
    chk_op(A.pie2pde.(f{1}),B.pie2pde.(f{1}),A,B,D_in,[],xvals,xvals_B,tol,[label,', pie2pde.',f{1}]);
end
for obj = {'x','w','u','y','z'}
    pa = A.pde2pie.(obj{1});    pb = B.pde2pie.(obj{1});
    if ~isequal(sort(fieldnames(pa)),sort(fieldnames(pb)))
        error("failed %s: the fields of pde2pie.%s differ.",label,obj{1})
    end
    for f = fieldnames(pa)'
        if strcmp(f{1},'C')
            chk_op(pa.C,pb.C,A,B,[],1./D.(obj{1}),xvals,xvals,tol,[label,', pde2pie.',obj{1},'.C']);
        elseif ~isequal(pa.(f{1}),pb.(f{1}))
            error("failed %s: pde2pie.%s.%s is %s, expected %s.",label,obj{1},f{1},mat2str(pa.(f{1})),mat2str(pb.(f{1})))
        end
    end
end
end

function chk_op(PA,PB,A,B,D_in,D_out,xvals,xvals_B,tol,label)
% PA applied to random inputs against PB applied to the inputs times D_in
% (per column-block, or per state of a 'polyopvar'), its output times D_out
% (per row-block); [] for no factor
if isequal(PA,PB) && isempty(D_in) && isempty(D_out)
    return
elseif ~isequal(class(PA),class(PB))
    error("failed %s: class %s, expected %s.",label,class(PA),class(PB))
elseif isa(PA,'polyopvar') && size(PA,1)==0 && size(PB,1)==0
    return      % no rows (e.g. gz without outputs): nothing to apply
end
try
    chk_op_values(PA,PB,A,B,D_in,D_out,xvals,xvals_B,tol,label);
catch err
    if startsWith(err.message,'failed ')
        rethrow(err)
    end
    error("failed %s: %s",label,err.message)
end
end

function chk_op_values(PA,PB,A,B,D_in,D_out,xvals,xvals_B,tol,label)
% The comparison of chk_op, by the class of PA
switch class(PA)
    case 'opvar'
        if ~isequal(size(PA.C),size(PB.C))
            error("failed %s: %s blocks, expected %s.",label,mat2str(size(PA.C)),mat2str(size(PB.C)))
        end
        [D_in,D_out] = fac_per_block(D_in,D_out,size(PA.C),label);
        for k=1:numel(PA.C)
            [i,j] = ind2sub(size(PA.C),k);
            ba = PA.C{k};   bb = PB.C{k};
            if isempty(ba) && isempty(bb), continue, end
            ref = ba;   if isempty(ref), ref = bb; end
            uk = rand_fun(ref.vars.in,ref.dims(2));
            Y = apply_block(ba,uk,ref.dims(1));
            Y_ref = D_out(i)*apply_block(bb,D_in(j)*uk,ref.dims(1));
            assert_close(Y,Y_ref,tol,sprintf('%s, block (%d,%d)',label,i,j));
        end
    case 'polyopvar'
        assert_close(apply_poly(PA,xvals),apply_poly(PB,xvals_B),tol,label);
    case 'tensopmat'
        if ~isequal(size(PA),size(PB))
            error("failed %s: size %s, expected %s.",label,mat2str(size(PA)),mat2str(size(PB)))
        elseif any(size(PA)==0)
            return
        elseif size(PA,2)~=size(A.x,1)
            error("failed %s: a %d x %d 'tensopmat' not acting on x is not compared.",label,size(PA,1),size(PA,2))
        end
        % As operators on the PIE state: D_in through xvals_B
        Y = apply_poly(PA*A.x,xvals);
        Y_ref = apply_poly(PB*B.x,xvals_B);
        if ~isempty(D_out)
            if numel(D_out)~=size(Y_ref,1)
                error("failed %s: setup: %d factors for %d rows.",label,numel(D_out),size(Y_ref,1))
            end
            Y_ref = diag(D_out)*Y_ref;
        end
        assert_close(Y,Y_ref,tol,label);
    otherwise
        if isnumeric(PA) && isequal(size(PA),size(PB)) && all(abs(PA(:)-PB(:))<=tol)
            return
        end
        error("failed %s: '%s' operators are not compared.",label,class(PA))
end
end

function [D_in,D_out] = fac_per_block(D_in,D_out,sz,label)
% A factor per column-block and per row-block, ones if none; one component
% per block needed to assign them
if isempty(D_in), D_in = ones(sz(2),1); end
if isempty(D_out), D_out = ones(sz(1),1); end
if numel(D_in)~=sz(2) || numel(D_out)~=sz(1)
    error("failed %s: setup: factors for %d x %d components, %d x %d blocks.",label,numel(D_out),numel(D_in),sz(1),sz(2))
end
end

function Y = apply_block(Pb,u,m)
% Pb*u, also for a zero block [] (m rows)
if isempty(Pb)
    Y = polynomial(zeros(m,size(u,2)));
else
    Y = apply_sopvar(Pb,u);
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
dY = Y-Yref;
err = full(max([0;abs(nonzeros(dY.coefficient))]));
scl = full(max([1;abs(nonzeros(Yref.coefficient))]));
if err>tol*scl
    error("failed %s: residual %.3e (largest coefficient %.3e).",label,err,scl)
end
end

function chk_error(fun,label)
% fun() must throw an error
is_err = false;
try
    fun();
catch
    is_err = true;
end
if ~is_err
    error("case_errors failed: %s was accepted.",label)
end
end
