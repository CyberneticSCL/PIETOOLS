function deps_scan(P, outdir, listfile)
% DEPS_SCAN(P,OUTDIR,LISTFILE) lists the MathWorks products that the tracked .m files of the
% PIETOOLS tree P (its toolbox folder) call directly. LISTFILE holds the files, one per line,
% relative to the repository root (git ls-files). Writes to OUTDIR:
%   installed_products.tsv  products installed on this machine
%   products_by_group.tsv   requiredFilesAndProducts(...,'toponly') per top-level folder
%   calls_by_product.tsv    every call (mlintmex -calls) that resolves into a product folder
% Path: the factory path plus the tree, without cleaning/, orphaned_file/, .claude/.
t0 = tic;
reset_path(P);      % path scripts cannot run in this static workspace (nested function)
w = which('pietools_path_update','-all');
assert(numel(w)==1 && startsWith(lower(w{1}),lower(P)), 'path: %s', strjoin(w,' | '));
fprintf('MATLAB %s, %s\n', version, char(datetime('now')));

% Installed products
v = ver;
fid = fopen(fullfile(outdir,'installed_products.tsv'),'w');
for k = 1:numel(v), fprintf(fid,'%s\t%s\n', v(k).Name, v(k).Version); end
fclose(fid);
fprintf('%d products installed\n', numel(v));

% Files, grouped by top-level folder of P
repo = fileparts(P);
rel = strtrim(readlines(listfile));
rel = rel(rel ~= "");
f = fullfile(repo, rel);
sub = extractAfter(rel, "PIETOOLS/");
top = extractBefore(sub, "/");
top(ismissing(top)) = "(root)";
groups = unique(top);
fprintf('%d files, %d groups\n\n', numel(f), numel(groups));

% 1. Products per group: MATLAB dependency analysis, direct calls only
fid = fopen(fullfile(outdir,'products_by_group.tsv'),'w');
fprintf(fid, 'group\tnfiles\tproduct\tcertain\n');
for g = 1:numel(groups)
    idx = top == groups(g);
    tg = tic;
    try
        [~, pl] = matlab.codetools.requiredFilesAndProducts(cellstr(f(idx)), 'toponly');
        for k = 1:numel(pl)
            fprintf(fid, '%s\t%d\t%s\t%d\n', groups(g), nnz(idx), pl(k).Name, pl(k).Certain);
        end
        lab = arrayfun(@(p) sprintf('%s(%d)', p.Name, p.Certain), pl, 'UniformOutput', false);
        fprintf('%-18s %4d files %6.1f s: %s\n', groups(g), nnz(idx), toc(tg), strjoin(lab, ', '));
    catch err
        fprintf(fid, '%s\t%d\tERROR %s\t\n', groups(g), nnz(idx), err.message);
        fprintf('%-18s ERROR %s\n', groups(g), err.message);
    end
end
fclose(fid);
fprintf('\ngroups done at %.1f s\n', toc(t0));

% 2. Calls that resolve into a product folder: matlabroot/toolbox/<X>, X not matlab, local, shared.
%    'plain'  = the first non-method resolution of the name lies in X (a dependency for any argument);
%    'method' = the name exists only as methods, none in the tree or core, some in X (runs only on
%               an object of a class of X).
tb = lower(fullfile(matlabroot,'toolbox'));
lP = lower(P);
core = ["matlab","local","shared"];
cache = containers.Map();  pname = containers.Map();
fid = fopen(fullfile(outdir,'calls_by_product.tsv'),'w');
fprintf(fid, 'folder\tproduct\tkind\tfunction\tfile\tline\n');
nU = 0;
for i = 1:numel(f)
    try
        s = mlintmex('-calls', char(f(i)));
    catch
        fprintf(fid, 'ERROR\t\t\t\t%s\t\n', rel(i)); continue
    end
    if i == 1, fprintf('mlintmex sample:\n%s\n', s(1:min(end,300))); end
    L = regexp(s, '(?m)^U\d+\s+(\d+)\s+\d+\s+(\S+)\s*$', 'tokens');
    nU = nU + numel(L);
    for k = 1:numel(L)
        nm = L{k}{2};
        if ~isKey(cache, nm), cache(nm) = classify(nm); end
        c = cache(nm);
        for j = 1:numel(c.fld)
            fld = c.fld{j};
            if ~isKey(pname, fld)
                vv = ver(fld);
                if isempty(vv), pname(fld) = fld; else, pname(fld) = vv(1).Name; end
            end
            fprintf(fid, '%s\t%s\t%s\t%s\t%s\t%s\n', fld, pname(fld), c.kind, nm, rel(i), L{k}{1});
        end
    end
end
fclose(fid);
fprintf('%d external calls scanned, %d distinct names; total %.1f s\n', nU, cache.Count, toc(t0));

    function c = classify(nm)
    % Location of the name: product folders it resolves to, and how.
        c = struct('kind','', 'fld',{{}});
        w = which(nm, '-all');
        if isempty(w), return, end
        lw = lower(w);
        ismeth = ~cellfun(@isempty, regexp(w, '%\s*\S+\s+method\s*$', 'once'));
        loc = strings(size(w));
        for jj = 1:numel(w)
            if contains(lw{jj}, lP), loc(jj) = "tree"; continue, end
            at = strfind(lw{jj}, [tb filesep]);
            if isempty(at), loc(jj) = "other"; continue, end
            rest = lw{jj}(at(1)+numel(tb)+1:end);
            x = string(regexp(rest, '^[^\\/)\s]+', 'match', 'once'));
            if ismember(x, core), loc(jj) = "core"; else, loc(jj) = x; end
        end
        plain = find(~ismeth, 1);
        if ~isempty(plain)
            if ~ismember(loc(plain), ["tree","core","other"])
                c.kind = 'plain';  c.fld = {char(loc(plain))};
            end
        elseif ~any(ismember(loc, ["tree","core"]))
            x = unique(loc(~ismember(loc, "other")));
            if ~isempty(x), c.kind = 'method';  c.fld = cellstr(x); end
        end
    end
end

function reset_path(P)
% Factory path plus the tree P, without cleaning/, orphaned_file/, .claude/
restoredefaultpath;
old = cd(P);  evalc('pietools_path_update');  cd(old);
warning('off','MATLAB:rmpath:DirNotFound');
pe = strsplit(path, pathsep);
drop = pe(contains(pe,[filesep '.claude']) | startsWith(pe,fullfile(P,'cleaning')) | ...
          startsWith(pe,fullfile(P,'orphaned_file')));
if ~isempty(drop), rmpath(strjoin(drop, pathsep)); end
end
