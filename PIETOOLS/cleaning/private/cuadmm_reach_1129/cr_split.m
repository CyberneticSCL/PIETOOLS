function S = cr_split(tags,kmax)
% S = CR_SPLIT(TAGS,KMAX) measures, for each kept dump tempdir/cr_<tag>, how
% much of the fill of chol(A A') (CR_FILL) comes from a few dense couplers:
% svec entries (rows of M = A', the pattern of At.txt) that appear in many
% equality rows. A A' = M'M = sum over svec entries k of M(k,:)'M(k,:), so
% the entries with more than KMAX(j) rows split off as a term of rank at
% most r_j = their number, A A' = Ms'Ms + Md'Md, and a solve with A A' is a
% sparse factor of Ms'Ms plus an r_j x r_j dense Woodbury system. For each
% KMAX(j): r_j, nnz and flops of chol(Ms'Ms) (COLAMD + SYMBFACT, as
% CR_FILL). Appends results/split.tsv.
%
% INPUT
% - tags: cell of char, the dump tags;
% - kmax: double vector, the row-count thresholds (Inf: no split).
here = fileparts(mfilename('fullpath'));
res = fullfile(here,'results');
S = struct('tag',{},'kmax',{},'r',{},'nnzL',{},'flops',{},'t',{});
for k = 1:numel(tags)
    wd = fullfile(tempdir,['cr_' tags{k}]);
    f = fullfile(wd,'At.txt');
    if ~exist(f,'file'),  fprintf('SPLIT %s: no At.txt\n',tags{k});  continue;  end
    m = sscanf(fileread(fullfile(wd,'con_num.txt')),'%d');
    fid = fopen(f,'r');   I = {};  J = {};
    while ~feof(fid)
        C = fscanf(fid,'%d %d %*f',[2 5e6]);
        if isempty(C),  break;  end
        fgetl(fid);   % the size limit stops fscanf before the value of the chunk's last triplet
        I{end+1} = C(1,:)';  J{end+1} = C(2,:)';  %#ok<AGROW>
    end
    fclose(fid);
    I = vertcat(I{:});  J = vertcat(J{:});
    M = sparse(I+1,J+1,1,max(I)+1,m);   clear I J C
    rc = full(sum(M~=0,2));               % equality rows per svec entry
    for j = 1:numel(kmax)
        t0 = tic;
        keep = rc <= kmax(j);
        Ms = M(keep,:);
        q = colamd(Ms);
        cnt = symbfact(Ms(:,q),'col');
        S(end+1) = struct('tag',tags{k},'kmax',kmax(j),'r',nnz(~keep), ...
            'nnzL',sum(cnt),'flops',sum(cnt.^2),'t',toc(t0)); %#ok<AGROW>
        fprintf('SPLIT %s: kmax %g, dense entries split off r %d, nnz(L of Ms''Ms) %.4g (%.2f%% of dense lower), flops %.3g, %.0f s\n', ...
            tags{k},kmax(j),nnz(~keep),sum(cnt),100*sum(cnt)/(m*(m+1)/2),sum(cnt.^2),S(end).t);
        clear Ms q cnt
        fl = fullfile(res,'split.tsv');
        if ~exist(fl,'file'),  fid = fopen(fl,'w');  fprintf(fid,'tag\tm\tkmax\tr\tnnzL\tflops\tt\n');  fclose(fid);  end
        r = S(end);
        fid = fopen(fl,'a');
        fprintf(fid,'%s\t%d\t%g\t%d\t%.6g\t%.6g\t%.1f\n',r.tag,m,r.kmax,r.r,r.nnzL,r.flops,r.t);
        fclose(fid);
    end
    clear M rc
end
end
