function c = apply_op(Kop,v,vars)
% C = APPLY_OP(KOP,V,VARS) applies the functional KOP to the function V,
% returning the result C.
%
% INPUTS
% - Kop:    m x n 'intop' object acting on
%           L2^{n}[[a1,b1]^d1 x ... x [aN,bN]^dN];
% - v:      n x p 'polynomial' (or 'double') array, representing a
%           polynomial function in L2^{n}[[a1,b1]^d1 x ... x [aN,bN]^dN],
%           or a 1 x d cell of the d factors of a monomial, see NOTES;
% - vars:   (optional) for V a 1 x d cell of factors, the 1 x d cell with
%           vars{k} the 'cellstr' of the spatial variables of the state of
%           factor k (empty for a constant factor), see NOTES;
%
% OUTPUTS
% - c:      m x p 'polynomial' array (m x p 'dpvar' array if Kop has
%           decision variables), representing the output of Kop upon acting
%           on v;
%
% NOTES
% - A polynomial v is a function of the copies s_1,...,s_d
%   (Kop.varnames.in) of each variable s in Kop.vars.in of which Kop has d
%   copies, or of s itself if d=1; the name s is rejected if d>1. If v
%   also depends on other variables, so does c.
% - v may also be given as a 1 x 1 cell {v}.
% - For a monomial of degree d>1, v may be the 1 x d cell {v1,...,vd} of
%   its factors, so that Kop acts on their tensor product v1 o ... o vd,
%   the Kronecker product with the first factor slowest.
%   The copies s_1,...,s_d of a variable s of the functional are then the
%   variable s of the factors in order, e.g. v(s_1,s_2) = v1(s_1)*v2(s_2).
%   If fewer than d factors depend on s, Kop must have as many copies of s
%   as there are such factors.
% - Without VARS, the factors depending on s are those whose value does,
%   so that the value of a state that is constant in s (e.g. a constant
%   history) is not supported in a monomial with such factors.

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - apply_op
%
% Copyright (C) 2026 PIETOOLS Team
%
% This program is free software; you can redistribute it and/or modify
% it under the terms of the GNU General Public License as published by
% the Free Software Foundation; either version 2 of the License, or
% (at your option) any later version.
%
% This program is distributed in the hope that it will be useful,
% but WITHOUT ANY WARRANTY; without even the implied warranty of
% MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
% GNU General Public License for more details.
%
% You should have received a copy of the GNU General Public License
% along with this program; if not, write to the Free Software
% Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA  02111-1307  USA
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% If you modify this code, document all changes carefully and include date
% authorship, and a brief description of modifications
%
% For support, contact M. Peet, Arizona State University at mpeet@asu.edu
% DJ, 11/24/2026: Initial coding;

% % Process the inputs
% Check that the functional is properly specified
if ~isa(Kop,'intop')
    error("First argument must be of type 'intop'.")
elseif ~Kop.chkval && ~isvalid(Kop)
    error("The 'intop' object is not properly declared.")
end
% Check that the function is properly specified
if iscell(v) && isscalar(v)
    v = v{1};
elseif iscell(v)
    if nargin<3
        vars = [];
    end
    v = kron_factors(v,Kop,vars);
end
if isa(v,'double')
    v = polynomial(v);
elseif ~isa(v,'polynomial')
    error("Second argument must be of type 'polynomial'.")
end
% Check that the dimensions match
[m,n] = size(Kop);
if n~=size(v,1)
    error("Row dimension of function must match column dimension of functional.")
end
p = size(v,2);
nd = numel(Kop.Zd);

% % Define Kop and v in terms of the same variables
% Extract the variables of integration
varnames = Kop.vars.in;
N = numel(varnames);
varnames_in = Kop.varnames.in_dum;
varnames_out = Kop.varnames.in;
pvars = cellfun(@(a) polynomial(a(:)),varnames_in,'UniformOutput',false);

% Replace variables in v by dummy variables for integration
v_varname = v.varname;
for i=1:N
    vnames_old = varnames_out{i};   % spatial variables
    vnames_new = varnames_in{i};    % dummy variables

    [~,ia,ib] = intersect(v_varname,vnames_old,'stable');
    v_varname(ia) = vnames_new(ib);
end
% Also account for degree 1 case, e.g. s1 instead of s1_1
varnames_in1 = cellfun(@(a) a{1},varnames_in,'UniformOutput',false);
% Bare names s, valid for a variable with a single copy only
names_bare = get_tensorvars(Kop.vars.in,1,{'bare','full'});
[~,ia,ib] = intersect(v_varname,names_bare,'stable');
% The bare s of a variable with several copies does not say which copy
is_multi = Kop.depmat.in(ib)>1;
if any(is_multi)
    idx = ib(find(is_multi,1));
    vnames_i = varnames_out{idx};
    error(['The function depends on ''%s'', but the functional has several ',...
        'copies of it: use %s instead.'],names_bare{idx},strjoin(vnames_i,', '));
end
v_varname(ia) = varnames_in1(ib);
v.varname = v_varname;

% % Apply the operator
if N==0
    % No spatial variables: Kop is a plain constant multiplier, which
    % multiplies v (v can still depend on variables other than the spatial
    % variables)
    Kc = kernels(Kop);
    c = Kc{1}*v;
    return
end

% Separate the monomials of v: the variables of integration, direction by
% direction, and the other variables, on which the result depends
[nmons,~,nZ] = Zdims(Kop.Z.in);
% Dummy variables of direction i: dpos(i)+1:dpos(i+1)
dpos = [0,cumsum(Kop.depmat.in)];
dumnames = [cell(1,0),varnames_in{:}];
np = n*p;
% Monomial in each row, entry (j,l) of v in column (l-1)*n+j
Cv = full(v.C);
nmv = size(Cv,1);
if nmv==0 || ~any(Cv(:))
    % v is zero
    if nd==0
        c = polynomial(zeros(m,p));
    else
        c = dpvar(sparse(m*(nd+1),p),zeros(1,0),cell(0,1),Kop.Zd,[m,p]);
    end
    return
end
vdeg = full(v.degmat);
[is_dum,loc] = ismember(v.varname(:),dumnames(:));
degD = zeros(nmv,numel(dumnames));
degD(:,loc(is_dum)) = vdeg(:,is_dum);
namesF = v.varname(~is_dum);
if isempty(namesF)
    Fdeg = zeros(1,0);      iF = ones(nmv,1);
else
    [Fdeg,~,iF] = unique(vdeg(:,~is_dum),'rows');
end
nF = size(Fdeg,1);
% Distinct monomials of v in the dummy variables of each direction
Mdeg = cell(1,N);       iM = zeros(nmv,N);      nmv_i = zeros(1,N);
for i=1:N
    [Mdeg{i},~,iM(:,i)] = unique(degD(:,dpos(i)+1:dpos(i+1)),'rows');
    nmv_i(i) = size(Mdeg{i},1);
end
% Coefficients of v in a tensor, with a dimension for the monomials in each
% direction, and one for the monomials in the other variables, the entries
% (f,j,l) in the last dimension, f fastest
szT = [nmv_i,nF];
idx = num2cell([iM,iF],1);
lin = sub2ind(szT,idx{:});
T = zeros(prod(szT),np);
for cc=1:np
    T(:,cc) = accumarray(lin,Cv(:,cc),[prod(szT),1]);
end
dimsT = [nmv_i,nF*np];
T = reshape(T,dimsT);

% Integral of the product of each monomial in the kernels and each monomial
% in v, along each direction, for each of the terms
int_order = Kop.int_order;
A = cell(1,N);
for i=1:N
    Zi = Kop.Z.in{i};       Mi = Mdeg{i};
    nzi = size(Zi,1);       nmi = size(Mi,1);
    % The exponents of all products, with the monomial in Zi changing
    % fastest
    S = Zi(repmat((1:nzi)',nmi,1),:) + Mi(repelem((1:nmi)',nzi,1),:);
    [Eu,~,iE] = unique(S,'rows');
    nE = size(Eu,1);
    pE = polynomial(speye(nE),Eu,varnames_in{i}(:),[nE,1]);
    ntrms_i = size(Kop.intmat{i},1);
    A{i} = cell(ntrms_i,1);
    for j=1:ntrms_i
        F = integrate_term(pE,Kop,int_order,pvars,i,j);
        A{i}{j} = reshape(F(iE),nzi,nmi);
    end
end

% Contract with the integrals along each direction, and combine with the
% coefficients
% Sparse: Cres has a row per decision variable
Cres = sparse(m*(nd+1),nF*p);
sz_params = [size_dims(Kop.params,1:N),1];
Cres = apply_regions(Cres,T,dimsT,1,cell(1,0),Kop,A,sz_params,nmons,nZ,n,p,nF);

% Declare the result
if nd==0 && isempty(namesF)
    c = polynomial(full(Cres));
elseif nd==0
    % Polynomial in the other variables: monomials as rows, entry (i,l) in
    % column (l-1)*m+i
    [ii,jj,vv] = find(Cres);
    ii = ii(:);     jj = jj(:);     vv = vv(:);
    f = mod(jj-1,nF)+1;     l = ceil(jj/nF);
    c = polynomial(sparse(f,(l-1)*m+ii,vv,nF,m*p),Fdeg,namesF(:),[m,p]);
else
    c = dpvar(sparse(Cres),Fdeg,namesF(:),Kop.Zd,[m,p]);
end

end
% % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % %



%% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %%
function Cres = apply_regions(Cres,T,dimsT,i,jidx,Kop,A,sz_params,nmons,nZ,n,p,nF)
% Integrate the coefficients T of the argument v along the directions
% i,...,N, for each combination of terms along these directions, and add
% Kop.params{r}*W_r to Cres for each term r, where
% W_r = int_r kron(I_n,z(s))*v(s) ds, for z(s) the monomials Kop.Z.in.
%
% INPUTS
% - Cres:       m*(nd+1) x nF*p sparse array, the sum so far, for nd
%               the number of decision variables;
% - T:          array of size dimsT, the coefficients of v, integrated
%               along the directions 1,...,i-1;
% - dimsT:      1 x (N+1) array, the dimensions
%               [nmv_i,...,nmv_N,nF*n*p,nmons(1),...,nmons(i-1)] of T, for
%               nmv_k the number of monomials of v along direction k;
% - i:          integer, the direction to integrate next;
% - jidx:       1 x (i-1) cell, the index of the term along each of the
%               directions 1,...,i-1;
% - Kop:        'intop' object;
% - A:          1 x N cell, with A{k}{j} the nmons(k) x nmv_k array of
%               integrals along direction k for term j;
% - sz_params:  1 x (N+1) array, [size(Kop.params,1:N),1];
% - nmons:      1 x N array, the number of monomials per direction;
% - nZ:         integer, the total number of monomials;
% - n, p, nF:   integers, the column dimension of Kop, the number of
%               columns of the argument, and the number of monomials in
%               the other variables;
%
% OUTPUTS
% - Cres:       m*(nd+1) x nF*p array, the input Cres with the
%               contributions of all terms along directions i,...,N added.
N = numel(Kop.vars.in);
if i>N
    % T has dimensions [nF*n*p,nmons_1,...,nmons_N]. Order the monomials
    % with the first variable changing slowest, and move the matrix columns
    % j to the rows, W_r has rows (j-1)*nZ+z
    Tz = permute(T,[N+1:-1:2,1]);
    Tz = reshape(Tz,[nZ,nF,n,p]);
    W = reshape(permute(Tz,[1,3,2,4]),[nZ*n,nF*p]);
    k = sub2ind(sz_params,jidx{:});
    % W sparse, so that the product with the parameter (a row per decision
    % variable) stays sparse
    Cres = Cres + Kop.params{k}*sparse(W);
    return
end
nterms_i = numel(A{i});
Tm = reshape(T,dimsT(1),[]);
for j=1:nterms_i
    % Integrate along direction i for term j, and move the monomials of the
    % kernel to the last dimension
    Tj = A{i}{j}*Tm;
    dims_new = [dimsT(2:end),nmons(i)];
    Tj = permute(reshape(Tj,[nmons(i),dimsT(2:end)]),[2:numel(dims_new),1]);
    Cres = apply_regions(Cres,Tj,dims_new,i+1,[jidx,{j}],Kop,A,sz_params,nmons,nZ,n,p,nF);
end
end
% % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % %



%% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %%
function F = integrate_term(pE,Kop,int_order,pvars,i,j)
% Integrate the polynomial vector pE in the dummy variables of direction i
% over the domain of term j along this direction, returning the vector of
% values.
%
% INPUTS
% - pE:         nE x 1 'polynomial' of monomials in the dummy variables
%               of direction i;
% - Kop:        'intop' object;
% - int_order:  1 x N cell, the order of integration (Kop.int_order);
% - pvars:      1 x N cell, with element k the dk x 1 'polynomial' vector
%               of the dummy variables of direction k;
% - i, j:       integers, the direction and the term;
%
% OUTPUTS
% - F:          nE x 1 array of type 'double', the integrals of pE.
intmat_i = Kop.intmat{i};
di = size(int_order{i},2);
A = intmat_i(:,1:2:end);
B = intmat_i(:,2:2:end);
% Determine the variables
pvars_i = [Kop.dom.in(i,1); pvars{i}; Kop.dom.in(i,2)];
% Determine the order of integration of the variables in term j
[~,order_j] = sort(int_order{i}(j,:));
Zj = pE;
for k=1:di
    % Determine the interval of integration for variable si_k
    idx = order_j(k);
    var = pvars_i(idx+1);
    L = pvars_i(A(j,idx)+1);
    U = pvars_i(B(j,idx)+1);
    % Perform the integration
    % Currently, prohibit boundary evaluation
    if isequal(A(j,idx),B(j,idx)) && ~ismember(A(j,idx),[0;di+1])
        % Multiplier operator (incl. evaluation at either boundary,
        % per chi_{[x,y]}(z):=delta(x,z) for x==y)
        Zj = subs(Zj,var,U);
    else
        % Integral operator
        Zj = int_simple(Zj,var,L,U);
    end
end
% The integrated polynomials have no variables left: the values are the
% coefficients, summed over the monomials
if any(any(Zj.degmat~=0))
    error("The integrated polynomial still depends on spatial variables.")
end
F = reshape(full(sum(Zj.C,1)),[],1);
end
% % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % %



%% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %%
function v = kron_factors(vc,Kop,vars)
% V = KRON_FACTORS(VC,KOP,VARS) returns the tensor product of the factors
% in the 1 x d cell VC, as a function of the copies s_1,...,s_ncp of each
% variable s of Kop, the k-th factor depending on s taking the copy s_k.
%
% INPUTS
% - vc:     1 x d cell of 'polynomial' (or 'double') factors in the
%           spatial variables Kop.vars.in;
% - Kop:    'intop' object, defining the copies of its variables;
% - vars:   1 x d cell, with vars{k} the 'cellstr' of the variables of the
%           state of factor k, or [] to take the variables of its value;
%
% OUTPUTS
% - v:      'polynomial', the Kronecker product of the factors.
d = numel(vc);
for j=1:d
    if isa(vc{j},'double')
        vc{j} = polynomial(vc{j});
    elseif ~isa(vc{j},'polynomial')
        error("Factors of the function must be of type 'polynomial'.")
    end
end
for i=1:numel(Kop.vars.in)
    ncp = Kop.depmat.in(i);
    has_var = cellfun(@(a) ismember(Kop.vars.in{i},a.varname),vc);
    % Copy of the variable in each factor: all factors have one if there
    % are d copies (also if the factor is constant), else only those
    % factors in which the variable occurs, which must match the copies
    if ~isempty(vars)
        % The factors whose state depends on s take the copies, also if
        % their value is constant in s
        is_dep = cellfun(@(a) any(strcmp(Kop.vars.in{i},a)),vars);
        if any(has_var & ~is_dep)
            error("A factor depends on variable "+Kop.vars.in{i}+", but its state does not.")
        elseif sum(is_dep)~=ncp
            error("The number of factors depending on variable "+Kop.vars.in{i}+" does not match the number of its copies in the functional.")
        end
        % Copies in the order of the factors whose state depends on s
        copies = zeros(1,d);
        copies(is_dep) = 1:ncp;
    elseif ncp==d
        copies = 1:d;
    elseif sum(has_var)==ncp
        copies = zeros(1,d);
        copies(has_var) = 1:ncp;
    else
        error("The number of factors depending on variable "+Kop.vars.in{i}+" does not match the number of its copies in the functional.")
    end
    % Rename the variable in each factor to its copy
    names_cp = get_tensorvars(Kop.vars.in{i},ncp,'full');
    for j=find(has_var(:))'
        vc{j}.varname(strcmp(vc{j}.varname,Kop.vars.in{i})) = names_cp(copies(j));
    end
end
% Kronecker product of the factors
v = vc{1};
for j=2:d
    v = kron(v,vc{j});
end
end
% % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % %