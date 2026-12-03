function pv_cost3(H)
% PV_COST3(H) the cost of ND_BOUND (local function of PIETOOLS_positivity
% in the export H, read from the file text) on the 3-D certificate of
% I - 0.5J at EP 0.25 on [0,1]^3 (1,892,800 decision variables in the
% light tier): the whole call, then ND_BOUND on Pe - Pop timed alone, with
% the sizes of the certificate blocks and the peak memory.
% MMP, 12/02/2026.
pv_setup(H);
tmp = fullfile(tempdir,'pv_cost3');     if ~exist(tmp,'dir'),   mkdir(tmp);     end
src = fileread(fullfile(H,'executives','PIETOOLS_positivity.m'));
i0 = strfind(src,'function m = coef_max(D)');
txt = ['function varargout = cst3_all(name,varargin)',newline, ...
       'f = str2func(name);  [varargout{1:nargout}] = f(varargin{:});',newline,'end',newline,newline,src(i0:end)];
fid = fopen(fullfile(tmp,'cst3_all.m'),'w');    fwrite(fid,txt);    fclose(fid);
addpath(tmp);   rehash;
st = lpisettings('light');  st.sop.verbose = true;
J = int2opvar(1,{'s1','s2','s3'},repmat([0 1],3,1));    P = eye_opvar(J) - 0.5*J;   ep = 0.25;
t0 = tic;   [~,info] = PIETOOLS_positivity(P,st,ep);    tt = toc(t0);
fprintf('call: %.1f s, certified %d, B %.3g, S %.3g, margin %.10g, peak %.2f GB\n',tt,info.certified,info.B,info.S,info.margin,pv_peak());
if isempty(info.Pop),   return,     end
Pe = P - ep*eye_opvar(P);
t1 = tic;   D = Pe - info.Pop;  td = toc(t1);
t2 = tic;   B = cst3_all('nd_bound',D);     tb = toc(t2);
nz = 0;     mx = [0 0];     nc = 0;
for k = 1:numel(info.Pop.C)
    Bk = info.Pop.C{k};     if ~isa(Bk,'sopvar'),   continue,   end
    a = [prod(cellfun(@numel,Bk.ZL)), prod(cellfun(@numel,Bk.ZR))];   if prod(a)>prod(mx),  mx = a;  end
    nc = nc + numel(Bk.params);     nz = nz + sum(cellfun(@nnz,Bk.params(:)));
end
fprintf('Pe - Pop: %.2f s; ND_BOUND: %.2f s, B %.3g; certificate: largest block %d x %d monomials, %d cells, %d nonzero coefficients; peak %.2f GB\n', ...
        td,tb,B,mx,nc,nz,pv_peak());
end
