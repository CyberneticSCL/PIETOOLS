function prob = Sedumi2Mosek(At,b,c,K) %#ok<STOUT,INUSD>
% SEDUMI2MOSEK (scratch shadow, 12/03/2026): records the size of the SDP
% that sossolve passes to MOSEK, then stops before the solver. At is the
% m x n matrix that sossolve passes (rows = equality constraints; columns
% = K.f free variables, then each PSD block vectorized in full). Also the
% number of rows touching each PSD block: an interior-point Schur
% complement couples every two rows that touch the same block.
fprintf('SDP: At %d x %d, nnz %d, norm(b) %.3e, nnz(b) %d, K.f %d, K.l %d, K.s [%s]\n', ...
    size(At,1),size(At,2),nnz(At),norm(b),nnz(b),getf(K,'f'),getf(K,'l'),num2str(getk(K,'s')));
ks = getk(K,'s');   ptr = getf(K,'f') + getf(K,'l');
touch = false(size(At,1),numel(ks));
for k = 1:numel(ks)
    touch(:,k) = any(At(:,ptr+(1:ks(k)^2)),2);     ptr = ptr + ks(k)^2;
end
tf = any(At(:,1:getf(K,'f')),2);
fprintf('ROWS touching each PSD block: [%s]; touching both: %d; only free variables: %d; touching free variables: %d\n', ...
    num2str(sum(touch,1)),nnz(all(touch,2)),nnz(~any(touch,2) & tf),nnz(tf));
error('pdj:stop','Stopped before the solver (shadow Sedumi2Mosek).');
end
function v = getf(K,f)
v = 0;  if isfield(K,f) && ~isempty(K.(f)),  v = sum(K.(f));  end
end
function v = getk(K,f)
v = [];  if isfield(K,f),  v = K.(f)(:)';  end
end
