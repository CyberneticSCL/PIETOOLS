function pv_cost2(H)
% PV_COST2(H) the cost of the a posteriori checks of PIETOOLS_positivity
% (RESCALE_DOM, OPNORM_BOUND, ND_BOUND; local functions read from the file
% text) against the whole call, on the export H, in 1, 2 and 3 variables:
% each operator is run at EP below its least value, then the checks are
% timed on its certificate, mapped to the unit box again. Sizes: the
% numbers of monomials of the certificate blocks (nZL x nZR) and cells.
% MMP, 12/02/2026.
pv_setup(H);
tmp = fullfile(tempdir,'pv_cost2');     if ~exist(tmp,'dir'),   mkdir(tmp);     end
src = fileread(fullfile(H,'executives','PIETOOLS_positivity.m'));
i0 = strfind(src,'function m = coef_max(D)');
txt = ['function varargout = cst_all(name,varargin)',newline, ...
       'f = str2func(name);  [varargout{1:nargout}] = f(varargin{:});',newline,'end',newline,newline,src(i0:end)];
fid = fopen(fullfile(tmp,'cst_all.m'),'w');     fwrite(fid,txt);    fclose(fid);
addpath(tmp);   rehash;
st = lpisettings('light');  st.sop.verbose = false;
cs = cases();
fprintf('%-26s %3s %9s %7s %8s %8s %8s %10s %9s %9s %7s\n','case','nv','ndv','t (s)','resc (s)','bound(s)','B','S','Bmap','blocks','peakGB');
for k = 1:numel(cs)
    c = cs(k);  P = c.P;    nv = numel(P.vars);
    if c.ep<0,  P = P - c.ep*eye_opvar(P);  c.ep = 0;   end     % shifted, as PV_TARGET
    t0 = tic;   [~,info] = PIETOOLS_positivity(P,st,c.ep);  tt = toc(t0);
    if ~info.certified
        fprintf('%-26s %3d %9d %7.1f  not certified (%s)\n',c.name,nv,info.shape.ndv,tt,info.status);   continue
    end
    unit = repmat([0 1],nv,1);
    Pe = 0.5*(P + P');  if c.ep>0,  Pe = Pe - c.ep*eye_opvar(P);    end
    t1 = tic;   [Peu,Bmap] = cst_all('rescale_dom',Pe,unit);    Pu = cst_all('rescale_dom',info.Pop,unit);  tr = toc(t1)/2;
    t2 = tic;
    if nv<=1,   B = cst_all('opnorm_bound',Peu - Pu);   else,   B = cst_all('nd_bound',Peu - Pu);   end
    tb = toc(t2);
    fprintf('%-26s %3d %9d %7.1f %8.3f %8.3f %8.2g %10.3g %9.2g %9s %7.2f\n',c.name,nv,info.shape.ndv,tt,tr,tb,B,info.S,Bmap,sizes(info.Pop),pv_peak());
end
end

function s = sizes(E)
% largest nZL x nZR over the blocks, and the number of cells
m = [0 0];  nc = 0;
for k = 1:numel(E.C)
    B = E.C{k};     if ~isa(B,'sopvar'),    continue,   end
    a = [prod(cellfun(@numel,B.ZL)), prod(cellfun(@numel,B.ZR))];
    if prod(a)>prod(m),     m = a;  end
    nc = nc + numel(B.params);
end
s = sprintf('%dx%d/%d',m,nc);
end

function cs = cases()
cs = struct('name',{},'P',{},'ep',{});
% 1-D: T'T of the heat equation (DD); a degree-10 multiplier on [1.63,3.62]
T = pv_heat(1,{'DD'});  TT = T'*T;
cs(end+1) = struct('name','1-D T''T','P',TT,'ep',0);
cs(end+1) = struct('name','1-D I-0.9pi^4T''T','P',eye_opvar(TT)-0.9*pi^4*TT,'ep',0.05);
F = pv_fam('F1x');  i = find(startsWith({F.name},'x052'),1);
cs(end+1) = struct('name','1-D x052 deg 10','P',F(i).P,'ep',F(i).truth.lam-1e-3*abs(F(i).truth.lam));
% 2-D: T2'T2, I + T2'T2, a degree-5 multiplier on [2,3]x[3,5]
T2 = pv_heat(2,{'DD','DD'});    TT2 = T2'*T2;
cs(end+1) = struct('name','2-D T2''T2','P',TT2,'ep',0);
cs(end+1) = struct('name','2-D I+T2''T2','P',eye_opvar(TT2)+TT2,'ep',0.5);
G = pv_fam('G9');   i = find(startsWith({G.name},'b02'),1);
cs(end+1) = struct('name','2-D b02 deg 5 [2,3]x[3,5]','P',G(i).P,'ep',G(i).truth.lam-1e-3*abs(G(i).truth.lam));
% 3-D: a multiplier on [2,3]x[3,5]x[-2,0] (inf 0.1); [p, a int; a, I] on R x L2[cube]
% (s1-2.5)^2+(s2-4)^2+(s3+1)^2+0.1 as one sopvar multiplier cell: ZL the
% Kronecker basis of degrees 0:2 per variable (first slowest), ZR degree 0
C = sparse(27,1);   C([1 10 19 4 7 2 3]) = [23.35 -5 1 -8 1 2 1];
prm = repmat({sparse(27,1)},3,3,3);     prm{1} = C;
v = {'s1','s2','s3'};  dm = [2 3;3 5;-2 0];
M = opvar({sopvar(prm,struct('in',{v},'out',{v}),{(0:2)',(0:2)',(0:2)'},{0,0,0},struct('in',dm,'out',dm),[1 1])});
cs(end+1) = struct('name','3-D multiplier off-box','P',M,'ep',0.05);
H = pv_fam('H2');
cs(end+1) = struct('name','3-D R x L2[cube]','P',H(1).P,'ep',H(1).truth.lam-1e-3*max(1,abs(H(1).truth.lam)));
end
