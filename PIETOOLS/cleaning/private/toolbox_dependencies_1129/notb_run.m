function notb_run(P, outdir, demos, budget_min)
% NOTB_RUN(P,OUTDIR,DEMOS,BUDGET_MIN) runs workloads of the PIETOOLS tree P with every MathWorks
% product but MATLAB off the path (entries under matlabroot/toolbox/X, X other than matlab, local,
% shared), then restores the path and repeats the PIESIM call as a control.
%   DEMOS   cell of script names in P/PIETOOLS_demos, run in order in the base workspace; a DEMO
%           that would start after BUDGET_MIN minutes is skipped.
%   OUTDIR  receives notb_results.tsv, one row per workload, appended as each finishes (a row
%           missing after a BEGIN line in the log is a crash).
t0 = tic;
setup_path(P);
fprintf('MATLAB %s, %s\nsedumi:   %s\nmosekopt: %s\n', version, char(datetime('now')), ...
    which('sedumi'), which('mosekopt'));
full_path = path;
tb = lower(fullfile(matlabroot,'toolbox'));
pe = strsplit(path, pathsep);
hide = false(size(pe));  fl = strings(size(pe));
for i = 1:numel(pe)
    lp = lower(pe{i});
    if startsWith(lp, [tb filesep])
        fl(i) = string(regexp(lp(numel(tb)+2:end), '^[^\\/]+', 'match', 'once'));
        hide(i) = ~ismember(fl(i), ["matlab","local","shared"]);
    end
end
fprintf('%d path entries; %d hidden, in %d product folders\n', numel(pe), nnz(hide), ...
    numel(unique(fl(hide))));
rmpath(strjoin(pe(hide), pathsep));
for nm = {'syms','sym','matlabFunction','fnder','spapi','fmincon','linprog','quadprog', ...
          'ss','lsim','lqr','normrnd','parpool','gpuArray'}
    fprintf('  exist(''%s'') = %d\n', nm{1}, exist(nm{1})); %#ok<EXIST>
end
set(groot,'DefaultFigureVisible','off');
out = fullfile(outdir,'notb_results.tsv');
fid = fopen(out,'w');  fprintf(fid,'workload\tmode\tstatus\tseconds\tframe\tmessage\n');  fclose(fid);
for k = 1:numel(demos)
    if toc(t0) > 60*budget_min
        log_row(out, {demos{k},'no products','SKIPPED (budget)',0,'',''});  continue
    end
    f = fullfile(P,'PIETOOLS_demos',[demos{k} '.m']);
    run_one(out, demos{k}, 'no products', @() evalin('base', sprintf('run(''%s'');', f)));
    echo off all;  close all force;  evalin('base','clear');
end
run_one(out, 'PIESIM numeric ic and w', 'no products', @piesim_numeric);
path(full_path);
run_one(out, 'PIESIM numeric ic and w', 'full path', @piesim_numeric);
fprintf('total %.1f s\n', toc(t0));
end

function run_one(out, name, mode, fh)
% Runs FH, logs status, time, first PIETOOLS frame of the error, and its message
fprintf('\n===== BEGIN %s [%s] %s\n', name, mode, char(datetime('now')));
t = tic;  frame = '';  msg = '';  status = 'PASS';
try
    fh();
catch err
    status = 'FAIL';
    msg = regexprep(err.message, '\s+', ' ');
    st = err.stack;
    i = find(contains(lower({st.file}), 'pietools'), 1);
    if ~isempty(i), [~,fn] = fileparts(st(i).file);  frame = sprintf('%s:%d', fn, st(i).line); end
end
log_row(out, {name, mode, status, toc(t), frame, msg});
fprintf('===== END %s [%s]: %s, %.1f s %s %s\n', name, mode, status, toc(t), frame, msg);
end

function log_row(out, r)
fid = fopen(out,'a');  fprintf(fid,'%s\t%s\t%s\t%.1f\t%s\t%s\n', r{:});  fclose(fid);
end

function piesim_numeric()
% The system of DEMO1, simulated from numeric initial values with a zero input: no sym in the caller
clear stateNameGenerator
pvar t s
x = pde_var('state',1,[],[]);   phi = pde_var('state',2,s,[0,1]);
w = pde_var('input',1);         r = pde_var('output',1);
c = 1;  b = .01;
eq_dyn = [diff(x,t,1)==-x
          diff(phi,t,1)==[0 1; c 0]*diff(phi,s,1)+[0;s]*w+[0 0;0 -b]*phi];
eq_out = r==int([1 0]*phi,s,[0,1]);
bc1 = [0 1]*subs(phi,s,0)==0;   bc2 = [1 0]*subs(phi,s,1)==x;
odepde = [eq_dyn;eq_out;bc1;bc2];
uinput.ic = [0.5, 0.5, 0];
uinput.w = 0;
opts.plot = 'no';  opts.N = 8;  opts.tf = 0.3;  opts.dt = 0.03;
PIESIM(odepde, opts, uinput);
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
