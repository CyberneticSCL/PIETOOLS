function ds_vpacheck(H,cases,out)
% DS_VPACHECK(H,CASES,OUT) for 1-D cases, the function-space residual of
% the solved certificate evaluated in double (DS_CHECK, OPNORM_BOUND) and
% in 50-digit arithmetic: the kernels of X and of its slack N (the
% derivative operator and its slack, or the KYP operator and its slack)
% are evaluated separately from the exact binary values of their stored
% coefficients with VPA, at Gauss-Legendre nodes (maxdeg + 2 per variable,
% exact for the squared polynomial kernels) and 201 points for a
% multiplier, subtracted in VPA, and rounded to double before the norms.
% Bv is then the bound of OPNORM_BOUND free of the rounding of the
% evaluation; Bd2 the same bound in double at the same nodes, Bd that of
% OPNORM_BOUND itself; errX the largest difference between the double and
% the VPA values of the kernels of X, over the largest |value|. (A first
% version on the 40 x 40 nodes of OPNORM_BOUND was stopped at 04:06: about
% 90 s of CPU in VPA without finishing the first case.)
% CASES: cell rows {exe,kind,dom,lam,ver}. Rows to results/OUT.csv.
% MMP, 12/03/2026.
ds_setup(H);    digits(50);
outf = fullfile(fileparts(mfilename('fullpath')),'..','results',[out,'.csv']);
for i = 1:size(cases,1)
    [exe,kind,dom,lam,ver] = cases{i,:};
    tag = sprintf('V%02d%s',i,ver);
    vb = 'a';   if strcmp(ver,'b'),  vb = 'b';   end
    sk = kind;  if strcmp(exe,'hinf'),   sk = 'G';   end
    [PIE,tr] = ds_sys(sk,dom,lam,vb);
    if strcmp(ver,'c'),     PIE = ds_unitpie(PIE);  end
    if strcmp(exe,'stab')
        [prog,~,info] = PIETOOLS_stability(PIE,[],'P');    Xm = info.aux.Dm;   gam = NaN;
    else
        [prog,~,gam,info] = PIETOOLS_Hinf_gain(PIE,[],'Q');    Xm = info.K;
    end
    Nm = info.N;
    X = getsol_lpivar(prog,Xm);     N = getsol_lpivar(prog,Nm);
    t0 = tic;
    Bd = ds_pos('opnorm_bound',-X - N);     S = ds_pos('opnorm_bound',X);
    [Bv,errX,cX,Bd2,dg] = vpa_bound(X,N);
    tv = toc(t0);
    xinf = NaN;     % the largest entry of the SDP solution (the cone vector)
    try,    xinf = full(max(abs(prog.solinfo.x)));    catch,  end
    row = struct('tag',tag,'exe',exe,'kind',kind,'a1',dom(1),'L1',diff(dom),'lam',lam, ...
                 'ratio',lam/tr.lamstar,'ver',ver,'status',info.status,'eta',info.hist(end).eta, ...
                 'relres',info.hist(end).relres,'gam',gam,'gamstar',tr.gam,'S',S,'Bd',Bd,'Bd2',Bd2,'Bv',Bv, ...
                 'errX',errX,'coefX',cX,'deg',dg,'xinf',xinf,'t',tv,'peakGB',ds_peak());
    ds_write(outf,row);
    fprintf(['  [%s] %s %s [%g,%g] lam/lam* %.3g ver %s: %s eta %.1e relres %.1e gam %.6g (gam* %.6g); S %.3e, B double %.3e (same nodes %.3e), ' ...
             'B vpa %.3e; X eval error %.1e (max|coef X| %.2e); max|x| %.2e; kernel degree %d; %.1f s\n'], ...
            tag,exe,kind,dom,row.ratio,ver,info.status,row.eta,row.relres,gam,tr.gam,S,Bd,Bd2,Bv,errX,cX,xinf,dg,tv);
end
fprintf('## ds_vpacheck done %s, peak %.2f GB\n',char(datetime('now')),ds_peak());
end


function [B,errX,cX,Bd,dg] = vpa_bound(X,N)
% The bound of OPNORM_BOUND on ||-X - N|| with the kernels evaluated in
% VPA (B) and in double (Bd) at the same nodes: Gauss-Legendre with
% maxdeg + 2 nodes per variable (exact for |k|^2 of the polynomial kernels,
% as ND_BOUND), a multiplier on 201 points; errX the largest difference of
% the double and VPA values of the kernels of X over their largest |value|;
% cX the largest |coefficient| of X; dg the largest degree of a kernel of X or
% N in one variable.
KX = pie2piesim(piess(X,X));    KX = KX.T;
KN = pie2piesim(piess(N,N));    KN = KN.T;
B = norm(full(double(KX.P)) + full(double(KN.P)));     Bd = B;
nm = {KX.var1.varname{1}, KX.var2.varname{1}};  a = KX.I(1);    b = KX.I(2);
ms = {KX.Q1,KN.Q1,KX.Q2,KN.Q2,KX.R.R0,KN.R.R0,KX.R.R1,KN.R.R1,KX.R.R2,KN.R.R2};
dg = 0;
for i = 1:numel(ms)
    if ~isempty(ms{i}) && ~isnumeric(ms{i})
        d = full(polynomial(ms{i}).degmat(:));  if ~isempty(d),    dg = max(dg,max(d));    end
    end
end
[x,w] = gn(dg+2,a,b);
errX = 0;   vmax = 0;   cX = 0;
pairs = {KX.Q1,KN.Q1,[x x],'L2'; KX.Q2,KN.Q2,[x x],'L2'; ...
         KX.R.R0,KN.R.R0,repmat(linspace(a,b,201)',1,2),'sup'};
[S1,S2] = ndgrid(x,x);  W = w*w';
pairs(end+1,:) = {KX.R.R1,KN.R.R1,[S1(:),S2(:)],'HS'};
pairs(end+1,:) = {KX.R.R2,KN.R.R2,[S1(:),S2(:)],'HS'};
for p = 1:size(pairs,1)
    [MX,MN,Z,kind] = pairs{p,:};
    if isempty(MX) && isempty(MN),  continue,   end
    [VX,DX] = pevv(MX,nm,Z);    [VN,DN] = pevv(MN,nm,Z);
    if isempty(VX),     VX = sym(zeros(size(VN)));  DX = zeros(size(VN));   end
    if isempty(VN),     VN = sym(zeros(size(VX)));  DN = zeros(size(VX));   end
    E = double(-VX - VN);   Ed = -DX - DN;
    if ~isempty(MX)
        d = max(abs(DX(:) - double(VX(:))));
        errX = max(errX,d);     vmax = max(vmax,max(abs(double(VX(:)))));
        if ~isnumeric(MX),  cX = max(cX,max(abs(full(polynomial(MX).coefficient(:)))));  end
    end
    B = B + nrm(E,kind,w,W);    Bd = Bd + nrm(Ed,kind,w,W);
end
errX = errX/max(vmax,realmin);
end

function m = nrm(E,kind,w,W)
% the norm of OPNORM_BOUND of the kernel values E (r x c x points)
switch kind
    case 'L2',  m = sqrt(sum(w.*squeeze(sum(sum(E.^2,1),2))));
    case 'sup', m = 0;  for i = 1:size(E,3),   m = max(m,norm(E(:,:,i)));  end
    case 'HS',  m = sqrt(sum(W(:).*squeeze(sum(sum(E.^2,1),2))));
end
end

function [V,Vd] = pevv(M,nm,X)
% the polynomial (or double) matrix M at the points X: V in VPA, Vd in
% double as PEV of PIETOOLS_positivity ([] if M is empty). VPA: a table of
% the powers of each variable, then one product per term.
if isempty(M),  V = [];     Vd = [];    return,     end
n = size(X,1);
if isnumeric(M),    V = repmat(vpa(sym(full(M),'f')),1,1,n);     Vd = repmat(full(M),1,1,n);     return,     end
M = polynomial(M);  r = M.matdim(1);    c = M.matdim(2);
[~,loc] = ismember(M.varname,nm);
D = full(M.degmat);     C = full(M.coefficient);
% double, as PEV
mon = ones(n,size(D,1));
for t = 1:size(D,1)
    for j = 1:numel(loc),   mon(:,t) = mon(:,t).*X(:,loc(j)).^D(t,j);   end
end
Vd = reshape((mon*C).',r,c,n);
% VPA
Pw = cell(1,numel(loc));
for j = 1:numel(loc)
    xv = vpa(sym(X(:,loc(j)),'f'));  Pw{j} = vpa(ones(n,max(D(:,j))+1));
    for k = 2:size(Pw{j},2),    Pw{j}(:,k) = Pw{j}(:,k-1).*xv;  end
end
V = vpa(zeros(n,r*c));
for t = 1:size(D,1)
    mt = vpa(ones(n,1));
    for j = 1:numel(loc),   if D(t,j)>0,    mt = mt.*Pw{j}(:,D(t,j)+1);     end,    end
    for e = find(C(t,:))
        V(:,e) = V(:,e) + vpa(sym(C(t,e),'f'))*mt;   % exact binary value
    end
end
V = reshape(V.',r,c,n);
end

function [x,w] = gn(n,a,b)
% Gauss-Legendre nodes and weights on [a,b], as GAUSS_NODES
k = 1:n-1;  be = k./sqrt(4*k.^2-1);
[Q,D] = eig(diag(be,1)+diag(be,-1));
[x,i] = sort(diag(D));  w = 2*Q(1,i).^2;
x = (b-a)/2*x + (a+b)/2;    w = (b-a)/2*w(:);
end
