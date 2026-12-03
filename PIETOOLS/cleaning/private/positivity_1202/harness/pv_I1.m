function pv_I1(H,parts,deltas,tier)
% PV_I1(H,PARTS,DELTAS,TIER) investigation of the UNSOUND grades of phase
% A: for the 1-D families PARTS (PV_FAM) at the target offsets DELTAS (as
% PV_SWEEP), runs the executive and, for each certificate, bounds the
% residual E = Pe - Pop, Pe = (P+P')/2 - EP*I, in operator norm:
%   ||E|| <= ||E.P|| + ||E.Q1||_L2 + ||E.Q2||_L2 + sup_s ||E.R0(s)||
%            + ||E.R1||_HS + ||E.R2||_HS    =: B,
% (triangle inequality; a multiplier has the norm of its sup, an integral
% operator at most its Hilbert-Schmidt norm), sup on 4001 points and the
% L2/HS norms by Gauss-Legendre quadrature (80 nodes; on the triangles
% th < s and th > s by masking, a first-order quadrature error there).
% With Pop >= 0, lam(P) >= EP - B: a certified EP above lam by at most B
% is explained by the residual. Rows to results/I1_<tier>.csv: fam, name,
% ep, lam (target truth), viol = EP - lam, B, ratio viol/B, scale (sup of
% |Pe| by the same bound), status, eta.
% MMP, 12/02/2026.
if nargin<4 || isempty(tier),   tier = 'light';     end
pv_setup(H);
st = lpisettings(tier);     st.sop.verbose = false;
here = fileparts(mfilename('fullpath'));
out = fullfile(pv_res(),sprintf('I1_%s.csv',tier));
for p = parts
    fam = p{1};     cs = pv_fam(fam);
    fprintf('\n######## I1 %s %s\n',fam,char(datetime('now')));
    for k = 1:numel(cs)
        P0 = cs(k).P;   tr = cs(k).truth;
        ref = tr.lam;   if isnan(ref),  ref = tr.lam_gal;   end
        if isnan(ref) || numel(P0.vars)>1,  continue,   end
        for d = deltas
            t = ref + d*max(1,abs(ref));
            if t>=0,    P = P0;     ep = t;     lam = ref;
            else,       P = P0 - t*eye_opvar(P0);   ep = 0;     lam = ref - t;
            end
            [~,info] = PIETOOLS_positivity(P,st,ep);
            row = struct('fam',fam,'name',sprintf('%s d%+g',cs(k).name,d),'ep',ep,'lam',lam, ...
                         'viol',ep-lam,'B',NaN,'ratio',NaN,'scale',NaN,'certified',info.certified, ...
                         'status',info.status,'eta',info.hist(end).eta);
            Pe = 0.5*(P + P');  if ep>0,    Pe = Pe - ep*eye_opvar(P);  end
            row.scale = opnorm_bound(Pe);
            if info.certified && ~isempty(info.Pop)
                row.B = opnorm_bound(Pe - info.Pop);
                row.ratio = row.viol/row.B;
            end
            fprintf('  [%s] ep %.4g lam %.4g viol %.3g B %.3g ratio %.3g scale %.3g cert %d %s\n', ...
                    row.name,ep,lam,row.viol,row.B,row.ratio,row.scale,info.certified,info.status);
            pv_write(out,row);
        end
    end
end
end

function B = opnorm_bound(E)
% Upper bound on the operator norm of the 1-D 'opvar' E (see PV_I1).
if isempty(E.vars),     B = norm(double(E.P));  return,     end
I = E.I;    a = I(1);   b = I(2);
v1 = E.vars{1};     v2 = [v1,'_dum'];
[xg,wg] = gauss(80,a,b);
B = 0;
if ~isempty(E.P) && numel(E.P)>0,   B = B + norm(double(E.P));  end
B = B + l2norm(E.Q1,v1,xg,wg) + l2norm(E.Q2,v1,xg,wg);
% Multiplier: sup over a grid of the spectral norm
R0 = polynomial(E.R.R0);
if numel(R0)>0
    sg = linspace(a,b,4001)';   V = evalmat(R0,{v1},sg);
    m = 0;  for i = 1:size(V,3),  m = max(m,norm(V(:,:,i)));  end
    B = B + m;
end
% Integral kernels: Hilbert-Schmidt norms on the two triangles
[S,Th] = ndgrid(xg,xg);     W = wg(:)*wg(:)';
RR = E.R;
for idx = 1:2
    if idx==1,  K = polynomial(RR.R1);  msk = Th(:)<S(:);   % int_a^s
    else,       K = polynomial(RR.R2);  msk = Th(:)>S(:);   % int_s^b
    end
    if numel(K)==0,     continue,   end
    V = evalmat(K,{v1,v2},[S(:),Th(:)]);
    f2 = squeeze(sum(sum(V.^2,1),2));
    B = B + sqrt(sum(W(:).*f2.*msk));
end
end

function n = l2norm(Q,v1,xg,wg)
Q = polynomial(Q);
if numel(Q)==0,     n = 0;  return,     end
V = evalmat(Q,{v1},xg(:));
n = sqrt(sum(wg(:).*squeeze(sum(sum(V.^2,1),2))));
end

function V = evalmat(M,names,X)
% V(:,:,i) = M at X(i,:), M a polynomial matrix in the variables NAMES
[r,c] = size(M);    V = zeros(r,c,size(X,1));
for i = 1:r
    for j = 1:c
        mij = M(i,j);
        if isempty(mij.varname),    V(i,j,:) = double(mij);
        else,                       V(i,j,:) = pv_peval(mij,names,X);
        end
    end
end
end

function [x,w] = gauss(n,a,b)
% Gauss-Legendre nodes and weights on [a,b] (Golub-Welsch)
k = 1:n-1;  be = k./sqrt(4*k.^2-1);
[V,D] = eig(diag(be,1)+diag(be,-1));
x = diag(D);    [x,i] = sort(x);    w = 2*V(1,i).^2;
x = (b-a)/2*x + (a+b)/2;    w = (b-a)/2*w(:);
end
