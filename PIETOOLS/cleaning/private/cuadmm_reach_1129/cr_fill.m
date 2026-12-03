function F = cr_fill(tags)
% F = CR_FILL(TAGS) measures, for each kept cuADMM work folder
% tempdir/cr_<tag> (CR_RUN with caps.keepdir), the fill of the Cholesky
% factor of the matrix cuADMM factorizes before its first iteration,
% A A' with A' the svec constraint matrix of At.txt (vec_len x m): the
% measure that priced cuADMM on coupled problems on 09/27/2026 (nnz of the
% factor, not m). A A' = M'*M with M = A', analysed by SYMBFACT(M,'col')
% under the COLAMD order, without forming A A'. Appends results/fill.tsv.
%
% INPUT
% - tags: cell of char, the run tags of the dumps.
% OUTPUT
% - F:    'struct' array with tag, m, vec_len, nnzAt, nnzL (factor),
%         flops (sum of squared column counts), t_read, t_symb (seconds).
here = fileparts(mfilename('fullpath'));
res = fullfile(here,'results');
F = struct('tag',{},'m',{},'vec_len',{},'nnzAt',{},'nnzL',{},'flops',{},'t_read',{},'t_symb',{});
for k = 1:numel(tags)
    wd = fullfile(tempdir,['cr_' tags{k}]);
    f = fullfile(wd,'At.txt');
    if ~exist(f,'file'),  fprintf('FILL %s: no At.txt\n',tags{k});  continue;  end
    t0 = tic;
    m = sscanf(fileread(fullfile(wd,'con_num.txt')),'%d');
    fid = fopen(f,'r');   I = {};  J = {};
    while ~feof(fid)                     % chunks of 5e6 triplets
        C = fscanf(fid,'%d %d %*f',[2 5e6]);
        if isempty(C),  break;  end
        fgetl(fid);   % the size limit stops fscanf before the value of the chunk's last triplet
        I{end+1} = C(1,:)';  J{end+1} = C(2,:)';  %#ok<AGROW>
    end
    fclose(fid);
    I = vertcat(I{:});  J = vertcat(J{:});
    vec_len = max(I)+1;
    M = sparse(I+1,J+1,1,vec_len,m);     % pattern of A' (svec rows, constraint columns)
    clear I J C
    t_read = toc(t0);
    t0 = tic;
    q = colamd(M);                       % fill-reducing order of the columns of M
    cnt = symbfact(M(:,q),'col');        % column counts of chol(M'*M) = chol(A A')
    t_symb = toc(t0);
    nnzAt = nnz(M);  clear M
    F(end+1) = struct('tag',tags{k},'m',m,'vec_len',vec_len,'nnzAt',nnzAt, ...
        'nnzL',sum(cnt),'flops',sum(cnt.^2),'t_read',t_read,'t_symb',t_symb); %#ok<AGROW>
    fprintf('FILL %s: m %d vec_len %d nnzAt %d nnz(L) %d (%.2f%% of dense lower) flops %.3g read %.0f s symb %.0f s\n', ...
        tags{k},m,vec_len,nnzAt,sum(cnt),100*sum(cnt)/(m*(m+1)/2),sum(cnt.^2),t_read,t_symb);
    clear cnt q
    fl = fullfile(res,'fill.tsv');
    if ~exist(fl,'file'),  fid = fopen(fl,'w');  fprintf(fid,'tag\tm\tvec_len\tnnzAt\tnnzL\tflops\tt_read\tt_symb\n');  fclose(fid);  end
    r = F(end);
    fid = fopen(fl,'a');
    fprintf(fid,'%s\t%d\t%d\t%d\t%d\t%.6g\t%.1f\t%.1f\n',r.tag,r.m,r.vec_len,r.nnzAt,r.nnzL,r.flops,r.t_read,r.t_symb);
    fclose(fid);
end
end
