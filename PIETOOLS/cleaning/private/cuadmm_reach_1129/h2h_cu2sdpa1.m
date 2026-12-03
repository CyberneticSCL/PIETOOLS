function P = h2h_cu2sdpa1(din,fout)
% P = H2H_CU2SDPA1(DIN,FOUT) writes the SDP of cuADMM's input files in DIN
% as an SDPA file FOUT with ONE PSD block, for cuHALLaR (one spectraplex
% variable): the PSD blocks of blk.txt placed along the diagonal of one
% matrix of order sum(ns) + 2k, followed by the 2k split free variables
% x = x+ - x- as diagonal entries. Equivalent to the multi-block program:
% the constraints touch only entries inside the original blocks, so the
% diagonal blocks of a feasible merged X are feasible (principal
% submatrices of a PSD matrix are PSD; a PSD diagonal entry is
% nonnegative), and the trace is unchanged.
fid = fopen(fullfile(din,'blk.txt'));  B = textscan(fid,'%s %d');  fclose(fid);
types = [B{1}{:}];  sz = double(B{2});
m = sscanf(fileread(fullfile(din,'con_num.txt')),'%d');
fid = fopen(fullfile(din,'At.txt'));  T = fscanf(fid,'%d %d %f',[3 Inf])';  fclose(fid);
fid = fopen(fullfile(din,'b.txt'));   Tb = fscanf(fid,'%d %d %f',[3 Inf])';  fclose(fid);
b = zeros(m,1);  if ~isempty(Tb), b(Tb(:,1)+1) = Tb(:,3); end
len = zeros(size(sz));  len(types=='s') = sz(types=='s').*(sz(types=='s')+1)/2;  len(types=='u') = sz(types=='u');
vec_len = sum(len);  off = [0; cumsum(len(:))];
ns = sz(types=='s');  k = sum(sz(types=='u'));  N = sum(ns) + 2*k;
% svec position -> global (i,j) in the merged block; free -> index
gi = zeros(vec_len,1);  gj = gi;  pf = gi;  g = 0;  kf = 0;
for q = 1:numel(sz)
    if types(q) == 's'
        n = sz(q);  [I,J] = find(triu(true(n)));
        p = off(q) + (1:numel(I))';  gi(p) = g + I;  gj(p) = g + J;  g = g + n;
    else
        p = off(q) + (1:sz(q))';  pf(p) = kf + (1:sz(q))';  kf = kf + sz(q);
    end
end
% the free variables follow all PSD blocks: x+ at g+t, x- at g+k+t
p = T(:,1) + 1;  con = T(:,2) + 1;  v = T(:,3);
s = gi(p) > 0;  offd = s & gi(p) ~= gj(p);  v(offd) = v(offd)/sqrt(2);
f = pf(p) > 0;
E = [con(s) ones(nnz(s),1) gi(p(s)) gj(p(s)) v(s);
     con(f) ones(nnz(f),1) g+pf(p(f)) g+pf(p(f)) v(f);
     con(f) ones(nnz(f),1) g+k+pf(p(f)) g+k+pf(p(f)) -v(f)];
E = sortrows(E,[1 3 4]);
fid = fopen(fout,'w');
fprintf(fid,'"cuADMM input %s, one block"\n%d\n1\n%d\n',din,m,N);
fprintf(fid,'%.17g ',b);  fprintf(fid,'\n');
fprintf(fid,'%d %d %d %d %.17g\n',E');
fclose(fid);
P = struct('m',m,'N',N,'g',g,'k',k);
fprintf('H2H1 %s: m %d, one block of order %d (PSD %d + 2 x %d free), entries %d\n',fout,m,N,g,k,size(E,1));
end
