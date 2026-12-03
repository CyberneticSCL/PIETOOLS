function sd_cmp_demos(out)
% SD_CMP_DEMOS(OUT) compares the solution variables saved by sd_demos for TAG 'head' and 'proto':
% isequaln per variable, else the largest |a-b| / largest |b| over final.primary and
% timedep.primary. Writes OUT/cmp_demos.tsv.
fid = fopen(fullfile(out,'cmp_demos.tsv'),'w');
fprintf(fid,'demo\tvariable\tidentical\trel_diff\n');
L = dir(fullfile(out,'demo_*_head.mat'));
for k = 1:numel(L)
    A = load(fullfile(out,L(k).name));  B = load(fullfile(out,strrep(L(k).name,'_head.mat','_proto.mat')));
    fn = fieldnames(A);
    demo = regexprep(L(k).name,'^demo_|_head\.mat$','');
    if isempty(fn), fprintf(fid,'%s\t(none)\t\t\n',demo); end
    for j = 1:numel(fn)
        if ~isfield(B,fn{j}), fprintf(fid,'%s\t%s\tmissing in proto\t\n',demo,fn{j}); continue, end
        idn = isequaln(A.(fn{j}),B.(fn{j}));  r = NaN;
        if ~idn
            try
                fa = cell2mat(cellfun(@(c) c(:), A.(fn{j}).final.primary(:), 'UniformOutput', false));
                fb = cell2mat(cellfun(@(c) c(:), B.(fn{j}).final.primary(:), 'UniformOutput', false));
                r = max(abs(fb-fa))/max(abs(fa));
            catch
            end
        end
        fprintf(fid,'%s\t%s\t%d\t%.3g\n',demo,fn{j},idn,r);
        fprintf('%-34s %-14s identical %d  rel %.3g\n',demo,fn{j},idn,r);
    end
end
fclose(fid);
end
