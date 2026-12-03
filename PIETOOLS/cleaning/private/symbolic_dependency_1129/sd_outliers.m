function sd_outliers(P, f1_head, symfree, lib_in, labels)
% SD_OUTLIERS(P,F1_HEAD,SYMFREE,LIB_IN,LABELS) examines the converted library examples whose
% solution differs most from HEAD: largest |x| of each solution, the error of each against the
% exact solution of the library at the final time where one exists (1D: per PDE state on the
% primary grid, as p0_f1 forms it), and, for 1D, the initial condition of each state: the sym
% expression of the library evaluated exactly (subs, then double) against the converted handle
% evaluated in floating point, on the grid.
sd_setup_path(P, false);
sx = sym('sx');
for k = 1:numel(labels)
    A = load(fullfile(f1_head,[labels{k} '.mat']));  S = load(fullfile(symfree,[labels{k} '.mat']));
    C = load(fullfile(lib_in,[labels{k} '.mat']));
    fa = cell2mat(cellfun(@(c) c(:), A.solution.final.primary(:), 'UniformOutput', false));
    fs = cell2mat(cellfun(@(c) c(:), S.solution.final.primary(:), 'UniformOutput', false));
    fprintf('\n%s: max|x| HEAD %.6g, sym-free %.6g, max|diff| %.3g\n', labels{k}, max(abs(fa)), max(abs(fs)), max(abs(fa-fs)));
    if startsWith(labels{k},'1D') && isfield(A.uinput,'exact')
        g = A.grid(:)';  nx = size(A.solution.final.primary{2},2);
        for n = 1:nx
            ex = double(subs(subs(A.uinput.exact(n),sx,g), A.solution.tf));
            fprintf('  state %d: error vs exact: HEAD %.3g, sym-free %.3g (max|exact| %.3g)\n', n, ...
                max(abs(A.solution.final.primary{2}(:,n)-ex(:))), max(abs(S.solution.final.primary{2}(:,n)-ex(:))), max(abs(ex)));
        end
        ic = A.uinput.ic;  if ~iscell(ic), ic = num2cell(ic); end
        for n = 1:numel(ic)
            if isa(ic{n},'sym') && ~isempty(symvar(ic{n})) && isa(C.uinput.ic{n},'function_handle')
                v1 = double(subs(ic{n}, sx, g));  v2 = C.uinput.ic{n}(g);
                fprintf('  ic %d on the grid: |sym (exact arithmetic) - handle (floating point)| max %.3g, max|ic| %.3g\n', ...
                    n, max(abs(v1-v2)), max(abs(v1)));
            end
        end
    end
end
end
