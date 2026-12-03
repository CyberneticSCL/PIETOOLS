function P = h2h_cu2sdpa(din,fout)
% P = H2H_CU2SDPA(DIN,FOUT) writes the SDP of cuADMM's input files in the
% folder DIN (blk.txt, con_num.txt, At.txt, b.txt, C.txt) as the SDPA
% sparse file FOUT, for the head-to-head of 11/30/2026, so that every
% solver reads the data cuADMM reads.
%
% cuADMM's coordinates are svec (SDPT3: upper triangle column-major,
% off-diagonal entries scaled by sqrt(2)), so an off-diagonal SDPA entry
% is the svec coefficient divided by sqrt(2): <A_k,X> = sum_i a_ii X_ii +
% 2 sum_{i<j} (a_p/sqrt(2)) X_ij = sum_p a_p svec(X)_p. The 'u' block (free
% variables, k of them) becomes a nonnegative LP block of size 2k, the
% last SDPA block: x = x(1:k) - x(k+1:2k).
%
% OUTPUT
% - P: 'struct' with the map from SDPA blocks back to svec positions, for
%      H2H_EVAL: m, vec_len, nS (PSD blocks), ns (their sizes), k (free
%      variables), pos (svec offsets per cuADMM block), types.
fid = fopen(fullfile(din,'blk.txt'));  B = textscan(fid,'%s %d');  fclose(fid);
types = [B{1}{:}];  sz = double(B{2});
m = sscanf(fileread(fullfile(din,'con_num.txt')),'%d');
fid = fopen(fullfile(din,'At.txt'));  T = fscanf(fid,'%d %d %f',[3 Inf])';  fclose(fid);
fid = fopen(fullfile(din,'b.txt'));   Tb = fscanf(fid,'%d %d %f',[3 Inf])';  fclose(fid);
fid = fopen(fullfile(din,'C.txt'));   Tc = fscanf(fid,'%d %d %f',[3 Inf])';  fclose(fid);
b = zeros(m,1);  if ~isempty(Tb), b(Tb(:,1)+1) = Tb(:,3); end
% svec position -> (SDPA block, i, j); free positions -> free index
len = zeros(size(sz));  len(types=='s') = sz(types=='s').*(sz(types=='s')+1)/2;  len(types=='u') = sz(types=='u');
vec_len = sum(len);  off = [0; cumsum(len(:))];
pb = zeros(vec_len,1);  pi_ = pb;  pj = pb;  pf = pb;   % block, row, col (PSD); free index
nS = 0;  ns = [];  k = 0;
for q = 1:numel(sz)
    if types(q) == 's'
        nS = nS + 1;  n = sz(q);  ns(end+1) = n;                         %#ok<AGROW>
        [I,J] = find(triu(true(n)));                                       % column-major upper triangle
        p = off(q) + (1:numel(I))';
        pb(p) = nS;  pi_(p) = I;  pj(p) = J;
    elseif types(q) == 'u'
        p = off(q) + (1:sz(q))';  pf(p) = k + (1:sz(q))';  k = k + sz(q);
    else
        error('h2h_cu2sdpa:blk','block type %s not handled',types(q));
    end
end
lp = nS + 1;                                                             % the LP block, last
% constraint entries: s-block entries, then the two halves of each free one
p = T(:,1) + 1;  con = T(:,2) + 1;  v = T(:,3);
s = pb(p) > 0;  offd = s & pi_(p) ~= pj(p);  v(offd) = v(offd)/sqrt(2);
Es = [con(s) pb(p(s)) pi_(p(s)) pj(p(s)) v(s)];
f = pf(p) > 0;
Ef = [con(f) repmat(lp,nnz(f),1) pf(p(f)) pf(p(f)) v(f);
      con(f) repmat(lp,nnz(f),1) k+pf(p(f)) k+pf(p(f)) -v(f)];
% objective (matrix 0), same mapping
Ec = zeros(0,5);
if size(Tc,2) == 3                       % a zero objective is written as the single token 0
    pc = Tc(:,1) + 1;  vc = Tc(:,3);  sc = pb(pc) > 0;
    oc = sc & pi_(pc) ~= pj(pc);  vc(oc) = vc(oc)/sqrt(2);
    fc = pf(pc) > 0;
    Ec = [zeros(nnz(sc),1) pb(pc(sc)) pi_(pc(sc)) pj(pc(sc)) vc(sc);
          zeros(nnz(fc),1) repmat(lp,nnz(fc),1) pf(pc(fc)) pf(pc(fc)) vc(fc);
          zeros(nnz(fc),1) repmat(lp,nnz(fc),1) k+pf(pc(fc)) k+pf(pc(fc)) -vc(fc)];
end
E = sortrows([Ec; Es; Ef],[1 2 3 4]);
bs = ns;  if k > 0, bs = [ns -2*k]; end
fid = fopen(fout,'w');
fprintf(fid,'"cuADMM input %s"\n%d\n%d\n',din,m,numel(bs));
fprintf(fid,'%d ',bs);  fprintf(fid,'\n');
fprintf(fid,'%.17g ',b);  fprintf(fid,'\n');
fprintf(fid,'%d %d %d %d %.17g\n',E');
fclose(fid);
P = struct('m',m,'vec_len',vec_len,'nS',nS,'ns',ns,'k',k,'types',types,'sz',sz, ...
    'nnzC',size(Ec,1),'nnzA',size(Es,1)+size(Ef,1),'normb',norm(b));
fprintf('H2H %s: m %d, vec_len %d, PSD blocks %s, free %d -> LP %d, entries %d, ||b|| %.3g, C entries %d\n', ...
    fout,m,vec_len,mat2str(ns),k,2*k,size(E,1),norm(b),size(Ec,1));
end
