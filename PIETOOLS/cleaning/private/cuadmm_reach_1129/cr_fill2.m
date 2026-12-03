function F = cr_fill2(tags)
% F = CR_FILL2(TAGS) measures the fill of chol(A A') for the kept dumps
% tempdir/cr_<tag> under the two orderings CHOLMOD chooses between, AMD
% and nested dissection (MATLAB's AMD and DISSECT on the pattern of A A'),
% and keeps the smaller: CR_FILL's COLAMD on A' gave 2.37e9 entries for
% the 96-field 1-D ladder where CHOLMOD found 1.06e9 (12:22). Appends
% results/fill2.tsv.
here = fileparts(mfilename('fullpath'));
res = fullfile(here,'results');
F = struct('tag',{},'m',{},'nnzAAt',{},'nnzL_amd',{},'nnzL_nd',{},'flops_amd',{},'flops_nd',{},'t',{});
for k = 1:numel(tags)
    wd = fullfile(tempdir,['cr_' tags{k}]);
    f = fullfile(wd,'At.txt');
    if ~exist(f,'file'),  fprintf('FILL2 %s: no At.txt\n',tags{k});  continue;  end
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
    M = sparse(I+1,J+1,1,max(I)+1,m);   clear I J C
    S = spones(M'*M);   clear M           % pattern of A A'
    nA = nnz(S);
    p = amd(S);         ca = symbfact(S(p,p));   clear p
    q = dissect(S);     cn = symbfact(S(q,q));   clear q S
    F(end+1) = struct('tag',tags{k},'m',m,'nnzAAt',nA,'nnzL_amd',sum(ca),'nnzL_nd',sum(cn), ...
        'flops_amd',sum(ca.^2),'flops_nd',sum(cn.^2),'t',toc(t0)); %#ok<AGROW>
    r = F(end);
    fprintf('FILL2 %s: m %d, nnz(AAt) %.4g, nnz(L) AMD %.4g, ND %.4g (flops %.3g, %.3g), %.0f s\n', ...
        r.tag,m,nA,r.nnzL_amd,r.nnzL_nd,r.flops_amd,r.flops_nd,r.t);
    fl = fullfile(res,'fill2.tsv');
    if ~exist(fl,'file'),  fid = fopen(fl,'w');  fprintf(fid,'tag\tm\tnnzAAt\tnnzL_amd\tnnzL_nd\tflops_amd\tflops_nd\tt\n');  fclose(fid);  end
    fid = fopen(fl,'a');
    fprintf(fid,'%s\t%d\t%.6g\t%.6g\t%.6g\t%.6g\t%.6g\t%.1f\n',r.tag,m,nA,r.nnzL_amd,r.nnzL_nd,r.flops_amd,r.flops_nd,r.t);
    fclose(fid);
    clear ca cn
end
end
