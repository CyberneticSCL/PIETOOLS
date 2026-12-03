function h2h_check(din,fout)
% H2H_CHECK(DIN,FOUT) converts cuADMM's input files in DIN to the SDPA file
% FOUT (H2H_CU2SDPA) and checks the conversion: at a random point (random
% symmetric PSD blocks, random free variables) <A_k,X> computed from the
% SDPA entries by the SDPA definition must equal At'*svec(X) from cuADMM's
% files (SDPT3 svec, off-diagonal x sqrt(2)).
P = h2h_cu2sdpa(din,fout);
rng(7);
X = cell(1,P.nS);  for q = 1:P.nS, G = randn(P.ns(q),3);  X{q} = G*G' + diag(rand(P.ns(q),1));  end
xf = randn(P.k,1);
% from cuADMM's files, through svec
fid = fopen(fullfile(din,'At.txt'));  T = fscanf(fid,'%d %d %f',[3 Inf])';  fclose(fid);
At = sparse(T(:,1)+1,T(:,2)+1,T(:,3),P.vec_len,P.m);
fid = fopen(fullfile(din,'blk.txt'));  B = textscan(fid,'%s %d');  fclose(fid);
types = [B{1}{:}];  sz = double(B{2});
v = zeros(P.vec_len,1);  o = 0;  iS = 0;
for q = 1:numel(sz)
    if types(q) == 's'
        iS = iS + 1;  n = sz(q);  W = X{iS}*sqrt(2);  W(1:n+1:end) = diag(X{iS});
        v(o+1:o+n*(n+1)/2) = W(triu(true(n)));  o = o + n*(n+1)/2;
    else
        v(o+1:o+sz(q)) = xf;  o = o + sz(q);
    end
end
y1 = At'*v;
% from the SDPA file, by its definition: sum_ij (A_k)_ij X_ij over the full
% symmetric matrix, i.e. off-diagonal entries counted twice
fid = fopen(fout);
for h = 1:5, fgetl(fid); end                     % comment, m, nblocks, structure, b
E = fscanf(fid,'%d %d %d %d %f',[5 Inf])';  fclose(fid);
xlp = [max(xf,0); max(-xf,0)];
y2 = zeros(P.m,1);
for e = find(E(:,1) > 0)'
    k = E(e,1);  q = E(e,2);  i = E(e,3);  j = E(e,4);  a = E(e,5);
    if q <= P.nS
        y2(k) = y2(k) + a*X{q}(i,j)*(1 + (i ~= j));
    else
        y2(k) = y2(k) + a*xlp(i);
    end
end
fprintf('H2H CHECK %s: max |<A_k,X>| %.3g, max difference %.3g (relative %.3g)\n', ...
    fout,max(abs(y1)),max(abs(y1-y2)),max(abs(y1-y2))/max(abs(y1)));
end
