function varargout = exec_unitbox(varargin)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% [PIEU,UB] = EXEC_UNITBOX(PIE) poses the PIE on the unit box. For a PIE on
% the box dom, row k the interval [a_k, a_k + L_k] of the variable s_k, on
% which some |s_k| exceeds 1, every operator X of the PIE is replaced by
% U*X*U', U the unitary map from L2 of dom onto L2 of [0,1]^nv,
%
%       (U x)(xi) = prod_k sqrt(L_k) x(a_k + L_k xi_k),
%
% and the identity on R^n. U*PIE*U' has the spectrum and the transfer
% functions of the PIE, and an LPI posed on it is the LPI of the PIE with
% every operator variable P replaced by U*P*U' (the affine map keeps the
% polynomial degrees). Its monomials s^i are at most 1 in modulus, where
% on dom they reach max(|a_k|,|a_k + L_k|)^i. A box within [-1,1]^nv (the
% unit box, the delay interval [-1,0] of a DDE) is not mapped.
%
% [X1,...,XN] = EXEC_UNITBOX(UB,X1,...,XN) maps objects solved for PIEU
% back to the domain of the PIE: an operator X between spaces of the PIE
% becomes U'*X*U (U' on its output side, U on its input side, the identity
% on R^n), so that P*T for the PIE equals U'*(Pu*Tu)*U.
%
% INPUT
% - PIE:      'pie_struct' object with 'opvar' operators (EXEC_PIE);
% - UB:       'struct' as returned below, or [] (nothing to map);
% - X1..XN:   objects to map: an 'opvar' object on the spaces of the PIE is
%             mapped; a 'struct' or 'cell' is mapped entry by entry; any
%             other object (a 'dopvar', a double, []) is returned as given.
%
% OUTPUT
% - PIEU:     'pie_struct' object, the PIE on [0,1]^nv; PIE itself when its
%             domain is within [-1,1]^nv or it has no spatial variable;
% - UB:       [] when PIEU is PIE; else 'struct' with fields
%               dom    nv x 2 double, the domain of PIE;
%               vars   1 x nv cellstr, its spatial variables (the rows of
%                      dom);
%               err    double, a bound on the operator norm of the rounding
%                      of the new coefficients, summed over the operators
%                      of PIEU;
%               PIE    'pie_struct' object, PIEU;
% - X1..XN:   the objects on the domain of the PIE.
%
% For support, contact M. Peet, Arizona State University at mpeet@asu.edu

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - exec_unitbox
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
% Initial coding MMP, 12/06/2026. The executives posed their LPIs on the
% domain of the PIE, where the monomial coefficients grow with the domain:
% on [10,11] the SDP rows reached norm 1.4e9, MOSEK reported 'optimal' at
% eta 3e-9 for false certificates (unstable heat equations certified
% stable, L2 gains 100 % below the truth), and on the unit box no false
% case was certified (record cleaning/private/domain_scaling_1203). The
% map is RESCALE_DOM and MONO_MAP of PIETOOLS_positivity (12/02/2026).
% Boxes within [-1,1]^nv are not mapped (maintainer, 12/06/2026): no
% monomial exceeds 1 in modulus there, and the map of the DDE boxes
% [-1,0] cost the library certificates of DDE18 and DDE24. The target is
% [0,1]^nv, not [-1,1]^nv: both certified the same cases, but on [0,1]^nv
% U is the identity, and operators mapped back from [0,1] keep smaller
% coefficient residuals (record cleaning/private/target_box_1206).

if isa(varargin{1},'pie_struct')
    % The PIE on the unit box: every operator with a spatial variable, when
    % some |s_k| exceeds 1 on the box (above, the monomials amplify a
    % coefficient residual by max|s|^degree)
    PIE = varargin{1};
    nv = size(PIE.dom,1);   unit = repmat([0 1],nv,1);
    if nv==0 || max(abs(PIE.dom(:)))<=1,    varargout = {PIE,[]};   return,     end
    ub = struct('dom',PIE.dom,'vars',{PIE.space.vars},'err',0,'PIE',[]);
    for f = {'T','Tw','Tu','A','Bw','Bu','Cz','Cy','Dzw','Dzu','Dyw','Dyu','K','Kw','Ku'}
        X = PIE.(f{1});
        if ~isa(X,'opvar') || isempty(X.vars),  continue,   end     % no L2 space
        [PIE.(f{1}),e] = rescale_box(X,repmat([0 1],numel(X.vars),1));
        ub.err = ub.err + e;
    end
    PIE.dom = unit;
    ub.PIE = PIE;
    varargout = {PIE,ub};
else
    % Objects solved on the unit box, back to the domain of the PIE
    ub = varargin{1};   varargout = varargin(2:end);
    if isempty(ub),     return,     end
    for i = 1:numel(varargout),     varargout{i} = map_back(varargout{i},ub);   end
end
end



function X = map_back(X,ub)
% X = MAP_BACK(X,UB) the object X on the unit box mapped to the domain
% UB.dom: an 'opvar' object by RESCALE_BOX, a 'struct' or 'cell' entry by
% entry, any other object unchanged.
% INPUT  X:  any object; UB: 'struct' of EXEC_UNITBOX.
% OUTPUT X:  the object on the domain of the PIE.
if isa(X,'opvar')
    if isempty(X.vars),     return,     end                 % R^n only
    [tf,iv] = ismember(X.vars,ub.vars);
    if ~all(tf)
        error('exec_unitbox:vars','The operator has a variable outside the PIE: %s.',strjoin(X.vars(~tf),', '));
    end
    X = rescale_box(X,ub.dom(iv,:));
elseif isstruct(X)
    for k = 1:numel(X)
        for f = fieldnames(X)'
            X(k).(f{1}) = map_back(X(k).(f{1}),ub);
        end
    end
elseif iscell(X)
    for k = 1:numel(X),     X{k} = map_back(X{k},ub);   end
end
end



function [E,err] = rescale_box(E,dnew)
% [E,ERR] = RESCALE_BOX(E,DNEW) the 'opvar' object U*E*U', U the unitary
% map from L2 of the domain E.dom to L2 of DNEW, (Ux)(xi) = prod_k
% sqrt(b_k) x(a_k + b_k xi_k), s_k = a_k + b_k xi_k the increasing affine
% map of DNEW onto E.dom. In the kernel of each parameter cell s_k becomes
% a_k + b_k xi_k (a triangular map of each Kronecker factor of ZL and ZR,
% MONO_MAP), with a factor b_k per integral direction (dt = b_k d eta) and
% sqrt(b_k) per variable of one side only; a multiplier direction has none.
% INPUT  E:     'opvar' object;
%        DNEW:  nv x 2 double, row k the new interval of E.vars{k}.
% OUTPUT E:     'opvar' object on DNEW;
%        ERR:   double; for DNEW the unit box, a bound on the operator norm
%               of the rounding of the new coefficients: per cell
%               gamma_n f sum_rc |C_rc| wL(r) wR(c), w the row sums of |T|,
%               gamma_n = n*eps for a product of matrices with inner
%               dimensions summing to n (64 added for the entries of T),
%               since a kernel is at most the sum of its |coefficients| on
%               the unit box.
vars = E.vars;  dold = E.dom;
b = (dold(:,2)-dold(:,1))./(dnew(:,2)-dnew(:,1));   a = dold(:,1) - b.*dnew(:,1);
Cn = E.C;   err = 0;
for k = 1:numel(Cn)
    Bk = Cn{k};
    if ~isa(Bk,'sopvar') || (isempty(Bk.vars.in) && isempty(Bk.vars.out)),     continue,   end
    vin = reshape(Bk.vars.in,1,[]);     vout = reshape(Bk.vars.out,1,[]);
    [~,io] = ismember(vout,vars);       [~,ii] = ismember(vin,vars);
    [TL,ZL] = mono_map(Bk.ZL,a(io),b(io));
    [TR,ZR] = mono_map(Bk.ZR,a(ii),b(ii));
    S3 = intersect(vin,vout);   n3 = numel(S3);
    f1 = prod(sqrt(b(ismember(vars,setxor(vin,vout)))));     % one side only
    q = Bk.dims(1);     p = Bk.dims(2);
    wL = kron(ones(q,1),sum(abs(TL),2));    wR = kron(ones(p,1),sum(abs(TR),2));
    gn = (size(TL,1) + size(TR,1) + 64)*eps;
    prm = Bk.params;
    for t = 1:numel(prm)
        C = prm{t};
        % A zero cell gets the size of the new bases (SOPVAR2SDOPVAR reads
        % every cell as a coefficient vector of that size)
        if isempty(C) || nnz(C)==0,     prm{t} = sparse(q*size(TL,2),p*size(TR,2));     continue,   end
        gam = ones(1,n3);   if n3>0,    gam = gamma_of_cell(t,n3);  end
        fi = prod(b(ismember(vars,S3(gam>1))));                 % integral directions
        prm{t} = (f1*fi)*(kron(speye(q),TL.')*sparse(C)*kron(speye(p),TR));
        err = err + gn*f1*fi*(wL.'*abs(sparse(C))*wR);
    end
    dom = struct('in',dnew(ii,:),'out',dnew(io,:));
    Cn{k} = sopvar(prm,Bk.vars,ZL,ZR,dom,Bk.dims);
end
meta = metadata(E);     meta.dom = dnew;
E = opvar(Cn,meta);
end



function [T,Zn] = mono_map(Z,a,b)
% [T,ZN] = MONO_MAP(Z,A,B) for the Kronecker monomial basis of exponents Z
% (cell, one column per variable, first variable slowest; DECODE_PARAMS):
% with s_j = a_j + b_j xi_j, Z(s) = T*ZN(xi), ZN{j} = (0:max(Z{j}))' and
% T = kron_j T_j, T_j(i,m+1) = nchoosek(e_i,m) a_j^(e_i-m) b_j^m (binomial
% expansion of s_j^e_i).
% INPUT  Z:     cell of exponent columns; A, B: double vectors, one entry
%               per variable.
% OUTPUT T:     double matrix, the map of the coefficients;
%        ZN:    cell, the full exponent columns of the new basis.
T = 1;  Zn = Z;
for j = 1:numel(Z)
    e = full(Z{j}(:));  d = max([e;0]);     Zn{j} = (0:d)';
    Tj = zeros(numel(e),d+1);
    for i = 1:numel(e)
        m = 0:e(i);
        Tj(i,m+1) = arrayfun(@(mm) nchoosek(e(i),mm),m).*a(j).^(e(i)-m).*b(j).^m;
    end
    T = kron(T,Tj);
end
end
