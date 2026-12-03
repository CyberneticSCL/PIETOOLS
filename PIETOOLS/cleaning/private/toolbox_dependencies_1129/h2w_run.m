function h2w_run(P)
% H2W_RUN(P) runs PIETOOLS_H2_norm (default settings) on the PIE of DEMO8 of the tree P with the
% full path, then with every product but MATLAB off the path, and prints the 1-D witness fields.
setup_path(P);
clear stateNameGenerator
pvar s t
x = pde_var('state',s,[0,1]);   w = pde_var('input',1);   z = pde_var('output',1);
pde = [diff(x,t,1)==diff(x,s,1)+(s-s^2)*w;  z==int(x,s,[0,1]);  subs(x,s,1)==0];
PIE = convert(pde,'pie');
report('full path', PIE);
tb = lower(fullfile(matlabroot,'toolbox'));
pe = strsplit(path, pathsep);
hide = false(size(pe));
for i = 1:numel(pe)
    lp = lower(pe{i});
    if startsWith(lp, [tb filesep])
        hide(i) = ~ismember(string(regexp(lp(numel(tb)+2:end), '^[^\\/]+', 'match', 'once')), ...
                            ["matlab","local","shared"]);
    end
end
rmpath(strjoin(pe(hide), pathsep));
report('no products', PIE);
end

function report(mode, PIE)
fprintf('\n===== %s: which(''lyap'') = "%s"\n', mode, which('lyap'));
[~,~,gam,~,~,info] = PIETOOLS_H2_norm(PIE);
Wt = info.witness;
if isempty(Wt), Wt = struct('ok',NaN,'note','(no witness)'); end
fprintf('===== %s: gam %.6g, h2_num %.6g, gap %.3g, witness.ok %d, note "%s"\n', ...
    mode, gam, info.h2_num, info.gap, Wt.ok, Wt.note);
end

function setup_path(P)
% Saved path (keeps SeDuMi, MOSEK) minus every entry in the repository, plus the tree P without
% cleaning/, orphaned_file/, .claude/
warning('off','MATLAB:rmpath:DirNotFound');
repo = fileparts(P);
pe = strsplit(path, pathsep);
rm = pe(startsWith(lower(pe), lower(repo)));
if ~isempty(rm), rmpath(strjoin(rm, pathsep)); end
old = cd(P);  evalc('pietools_path_update');  cd(old);
pe = strsplit(path, pathsep);
drop = pe(contains(pe,[filesep '.claude']) | startsWith(pe,fullfile(P,'cleaning')) | ...
          startsWith(pe,fullfile(P,'orphaned_file')));
if ~isempty(drop), rmpath(strjoin(drop, pathsep)); end
w = which('pietools_path_update','-all');
assert(numel(w)==1 && startsWith(lower(w{1}),lower(P)), 'path: %s', strjoin(w,' | '));
end
