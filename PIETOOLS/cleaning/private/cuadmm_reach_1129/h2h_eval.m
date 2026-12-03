function R = h2h_eval(din,x)
% R = H2H_EVAL(DIN,X) scores a point X of the SDP in cuADMM's input files
% in the folder DIN (head-to-head of 11/30/2026), the same way for every
% solver: relres = ||At'*x - b|| / ||b|| in cuADMM's coordinates, and the
% least eigenvalue of each PSD block relative to the largest eigenvalue
% of that block.
%
% INPUT
% - x: either the svec vector (vec_len x 1, as cuADMM's X_opt.txt), or a
%      'struct' with fields X (cell, one dense symmetric matrix per PSD
%      block, in blk.txt order) and xf (k x 1, the free variables).
% OUTPUT
% - R: 'struct' with relres, mineig_rel (worst block), mineig (per block),
%      trace (sum of block traces + sum |xf|), vec_len.
fid = fopen(fullfile(din,'blk.txt'));  B = textscan(fid,'%s %d');  fclose(fid);
types = [B{1}{:}];  sz = double(B{2});
m = sscanf(fileread(fullfile(din,'con_num.txt')),'%d');
fid = fopen(fullfile(din,'At.txt'));  T = fscanf(fid,'%d %d %f',[3 Inf])';  fclose(fid);
fid = fopen(fullfile(din,'b.txt'));   Tb = fscanf(fid,'%d %d %f',[3 Inf])';  fclose(fid);
b = zeros(m,1);  if ~isempty(Tb), b(Tb(:,1)+1) = Tb(:,3); end
len = zeros(size(sz));  len(types=='s') = sz(types=='s').*(sz(types=='s')+1)/2;  len(types=='u') = sz(types=='u');
vec_len = sum(len);  off = [0; cumsum(len(:))];
At = sparse(T(:,1)+1,T(:,2)+1,T(:,3),vec_len,m);
if isstruct(x)                          % dense blocks -> svec
    v = zeros(vec_len,1);  iS = 0;  iF = 0;
    for q = 1:numel(sz)
        if types(q) == 's'
            iS = iS + 1;  X = (x.X{iS} + x.X{iS}')/2;  n = sz(q);
            W = X*sqrt(2);  W(1:n+1:end) = diag(X);
            v(off(q)+1:off(q+1)) = W(triu(true(n)));
        else
            v(off(q)+1:off(q+1)) = x.xf(iF+1:iF+sz(q));  iF = iF + sz(q);
        end
    end
    x = v;
end
x = x(:);
R.relres = norm(At'*x - b)/norm(b);
R.mineig = [];  R.trace = 0;
for q = 1:numel(sz)
    seg = x(off(q)+1:off(q+1));
    if types(q) == 's'
        n = sz(q);  X = zeros(n);  X(triu(true(n))) = seg;
        X = X/sqrt(2);  X(1:n+1:end) = X(1:n+1:end)*sqrt(2);  X = X + triu(X,1)';
        e = eig(X);  R.mineig(end+1) = min(e)/max(max(e),eps);  R.trace = R.trace + sum(e);
    else
        R.trace = R.trace + sum(abs(seg));
    end
end
R.mineig_rel = min(R.mineig);  R.vec_len = vec_len;
end
