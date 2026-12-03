function reg_run(P, what, outfile, opt)
% REG_RUN(P,WHAT,OUTFILE,OPT) regression runs for the lyap and fnder replacements, tree P.
%   WHAT = 'ex2'  PIESIM library example 1-D 2 (sampled boundary disturbances) at the options of
%                 p0_f1 (fixture F1); OPT = 'head': the HEAD copies in OUTFILE's folder/head shadow
%                 the tree, 'hidden': every product but MATLAB and Symbolic off the path, '' none.
%                 Saves solution and grid to OUTFILE.
%   WHAT = 'te'   test_executives(true); OPT = 'hidden': every product but MATLAB off the path.
setup_path(P);
switch opt
    case 'head',    addpath(fullfile(fileparts(outfile),'head'),'-begin');
    case 'hidden'
        if strcmp(what,'ex2'),  hide_products(["matlab","local","shared","symbolic"]);
        else,                   hide_products(["matlab","local","shared"]);    end
end
fprintf('PIESIM_initial_setup: %s\npie_witness: %s\nlyap: "%s"  fnder: "%s"\n', ...
    which('PIESIM_initial_setup'), which('pie_witness'), which('lyap'), which('fnder'));
t = tic;
switch what
    case 'ex2'
        [PDE,uinput] = examples_pde_library_PIESIM_1D(2);
        opts = struct('N',16,'tf',0.1,'intScheme',1,'Norder',2,'dt',1e-3, ...
                      'plot','no','ploteig','no','ifexact',isfield(uinput,'exact'));
        [solution, grid] = PIESIM(PDE, opts, uinput);
        save(outfile,'solution','grid');
    case 'te'
        cd(fullfile(P,'testing_codes','private','executives','tests'));
        test_executives(true);
end
fprintf('%s [%s]: %.1f s\n', what, opt, toc(t));
end

function hide_products(keep)
% rmpath every entry under matlabroot/toolbox/X for X not in KEEP
tb = lower(fullfile(matlabroot,'toolbox'));
pe = strsplit(path, pathsep);
hide = false(size(pe));
for i = 1:numel(pe)
    lp = lower(pe{i});
    if startsWith(lp, [tb filesep])
        hide(i) = ~ismember(string(regexp(lp(numel(tb)+2:end), '^[^\\/]+', 'match', 'once')), keep);
    end
end
rmpath(strjoin(pe(hide), pathsep));
fprintf('%d path entries hidden\n', nnz(hide));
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
