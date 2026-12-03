function h2h_check1(din,fout)
% H2H_CHECK1(DIN,FOUT) writes the one-block SDPA file FOUT (H2H_CU2SDPA1)
% and checks it as H2H_CHECK does: at a random point, <A_k,X> from the
% file by the SDPA definition against At'*svec(X) from cuADMM's files.
P = h2h_cu2sdpa1(din,fout);
fid = fopen(fullfile(din,'blk.txt'));  B = textscan(fid,'%s %d');  fclose(fid);
types = [B{1}{:}];  sz = double(B{2});
fid = fopen(fullfile(din,'At.txt'));  T = fscanf(fid,'%d %d %f',[3 Inf])';  fclose(fid);
len = zeros(size(sz));  len(types=='s') = sz(types=='s').*(sz(types=='s')+1)/2;  len(types=='u') = sz(types=='u');
At = sparse(T(:,1)+1,T(:,2)+1,T(:,3),sum(len),P.m);
rng(7);  v = zeros(sum(len),1);  o = 0;  Xs = {};  xf = randn(P.k,1);
for q = 1:numel(sz)
    if types(q) == 's'
        n = sz(q);  G = randn(n,3);  X = G*G' + diag(rand(n,1));  Xs{end+1} = X;  %#ok<AGROW>
        W = X*sqrt(2);  W(1:n+1:end) = diag(X);  v(o+1:o+n*(n+1)/2) = W(triu(true(n)));  o = o + n*(n+1)/2;
    else
        v(o+1:o+sz(q)) = xf;  o = o + sz(q);
    end
end
y1 = At'*v;
Xg = blkdiag(Xs{:},diag([max(xf,0); max(-xf,0)]));
fid = fopen(fout);  for h = 1:5, fgetl(fid); end
E = fscanf(fid,'%d %d %d %d %f',[5 Inf])';  fclose(fid);
lin = sub2ind(size(Xg),E(:,3),E(:,4));
y2 = accumarray(E(:,1),E(:,5).*Xg(lin).*(1 + (E(:,3) ~= E(:,4))),[P.m 1]);
fprintf('H2H1 CHECK %s: max |<A_k,X>| %.3g, relative difference %.3g\n',fout,max(abs(y1)),max(abs(y1-y2))/max(abs(y1)));
end
