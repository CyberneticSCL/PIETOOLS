function S = cr_aat(tags)
% S = CR_AAT(TAGS) counts, for each kept dump tempdir/cr_<tag>, the entries
% of A A' (both triangles, as cholmod_aat stores it), to tell whether the
% dense Cholesky factors of CR_FILL come from A A' itself or from fill-in
% during elimination. With A' = M (vec_len x m), (A A')(i,j) ~= 0 when
% constraints i and j share an svec entry; the count is bounded by the sum
% over svec entries of (constraints touching the entry)^2, and M'*M is
% formed only when that bound is below 6e8 (RAM shared with other runs). Appends results/aat.tsv.
here = fileparts(mfilename('fullpath'));
res = fullfile(here,'results');
S = struct('tag',{},'m',{},'nnzAt',{},'rowmax',{},'bound',{},'nnzAAt',{},'t',{});
for k = 1:numel(tags)
    wd = fullfile(tempdir,['cr_' tags{k}]);
    f = fullfile(wd,'At.txt');
    if ~exist(f,'file'),  fprintf('AAT %s: no At.txt\n',tags{k});  continue;  end
    t0 = tic;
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
    rc = accumarray(I+1,1);              % constraints per svec entry
    bound = sum(rc.^2);
    nA = NaN;
    if bound < 6e8
        M = sparse(I+1,J+1,true,max(I)+1,m);   clear I J
        nA = nnz(M'*M);
    end
    S(end+1) = struct('tag',tags{k},'m',m,'nnzAt',numel(rc(rc>0)),'rowmax',max(rc), ...
        'bound',bound,'nnzAAt',nA,'t',toc(t0)); %#ok<AGROW>
    fprintf('AAT %s: m %d, svec entries used %d, max constraints per entry %d, bound %.4g, nnz(AAt) %.6g (%.2f%% of dense), %.0f s\n', ...
        tags{k},m,S(end).nnzAt,max(rc),bound,nA,100*nA/m^2,S(end).t);
    clear I J rc M
    fl = fullfile(res,'aat.tsv');
    if ~exist(fl,'file'),  fid = fopen(fl,'w');  fprintf(fid,'tag\tm\tentries_used\trowmax\tbound\tnnzAAt\tt\n');  fclose(fid);  end
    r = S(end);
    fid = fopen(fl,'a');
    fprintf(fid,'%s\t%d\t%d\t%d\t%.6g\t%.6g\t%.1f\n',r.tag,r.m,r.nnzAt,r.rowmax,r.bound,r.nnzAAt,r.t);
    fclose(fid);
end
end
