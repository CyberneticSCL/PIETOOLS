function cf_run(P)
% CF_RUN(P) simulates a heat equation with a sampled disturbance (2 x nt array [t; w]) through
% PIESIM of the tree P, with the Curve Fitting Toolbox off the path: the disturbance at the
% boundary x(0) = w, then in the domain; then the boundary case with the full path.
setup_path(P);
full_path = path;
tb = lower(fullfile(matlabroot,'toolbox'));
pe = strsplit(path, pathsep);
rmpath(strjoin(pe(startsWith(lower(pe), [tb filesep 'curvefit'])), pathsep));
fprintf('which(''fnder'') = "%s", which(''syms'') = "%s"\n', which('fnder'), which('syms'));
run_case('boundary input, no Curve Fitting', 'boundary');
run_case('domain input, no Curve Fitting', 'domain');
path(full_path);
fprintf('which(''fnder'') = "%s"\n', which('fnder'));
run_case('boundary input, full path', 'boundary');
end

function run_case(label, where)
clear stateNameGenerator
pvar t s
x = pde_var('state',1,s,[0,1]);   w = pde_var('input',1);
if strcmp(where,'boundary')
    pde = [diff(x,t)==diff(x,s,2);    subs(x,s,0)==w;  subs(x,s,1)==0];
else
    pde = [diff(x,t)==diff(x,s,2)+w;  subs(x,s,0)==0;  subs(x,s,1)==0];
end
tt = linspace(0,1,21);
uinput.w = [tt; sin(tt)];
uinput.ic = 0;
opts.plot = 'no';  opts.N = 8;  opts.tf = 0.2;  opts.dt = 0.01;
try
    PIESIM(pde, opts, uinput);
    fprintf('===== %s: PASS\n', label);
catch err
    st = err.stack;  i = find(contains(lower({st.file}), 'pietools'), 1);  fr = '';
    if ~isempty(i), [~,fn] = fileparts(st(i).file);  fr = sprintf('%s:%d', fn, st(i).line); end
    fprintf('===== %s: FAIL at %s: %s\n', label, fr, regexprep(err.message,'\s+',' '));
end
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
