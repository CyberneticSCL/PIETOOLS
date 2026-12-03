function row = cr_run(id,ex,args,solver,tier,caps,tag)
% ROW = CR_RUN(ID,EX,ARGS,SOLVER,TIER,CAPS,TAG) runs one executive on one
% case of the cuADMM reach study through the standard user path,
% st.sos_opts.solver = SOLVER, and appends a row to results/runs.tsv.
%
% INPUT
% - id:     char, the case of CR_CASE;
% - ex:     char, the executive, e.g. 'PIETOOLS_stability';
% - args:   cell, its arguments after (PIE,st), e.g. {'P'};
% - solver: char, 'cuadmm', 'mosek' or 'sedumi';
% - tier:   char, the tier of LPISETTINGS, e.g. 'light';
% - caps:   'struct' with the cuADMM options tol, maxit, timeout (seconds),
%           ignored for the other solvers; optional field dwplus: added to
%           st.sop.dw_feas at the PIE's dimension, so that the first pass
%           is the program MOSEK's raise loop reaches (cuADMM decides no
%           infeasibility, so the loop never raises for it);
% - tag:    char, the run label (row id and file name).
%
% OUTPUT
% - row:    'struct', the row written: program size (m, Kf, Ks, nnzAt),
%           times (PIE build, executive), status, gam, solver figures.
here = fileparts(mfilename('fullpath'));
res = fullfile(here,'results');  if ~exist(res,'dir'), mkdir(res); end
row = struct('tag',tag,'id',id,'ex',ex,'args',strjoin(cellfun(@char,args,'UniformOutput',false),','), ...
    'solver',solver,'tier',tier,'t_start',posixtime(datetime('now')),'dim',NaN,'n',NaN, ...
    'lamfrac',NaN,'m',NaN,'Kf',NaN,'nblk',NaN,'Nmax',NaN,'Ks','','nnzAt',NaN,'t_pie',NaN, ...
    't_exec',NaN,'status','','passes',NaN,'gam',NaN,'gam_exact',NaN,'relres',NaN,'eta',NaN, ...
    'numerr',NaN,'iter',NaN,'t_setup',NaN,'t_solve',NaN,'cu_pinf',NaN,'cu_dinf',NaN, ...
    'cu_gap',NaN,'converged',NaN,'cpusec',NaN,'dwplus',NaN,'workdir_MB',NaN,'err','');
try
    [PIE,meta] = cr_case(id);
    row.dim = meta.dim;  row.n = meta.n;  row.lamfrac = meta.lamfrac;
    row.gam_exact = meta.gam_exact;  row.t_pie = meta.t_pie;
    st = lpisettings(tier);
    st.sos_opts.solver = solver;   st.sos_opts.simplify = false;
    wd = '';
    if strcmp(solver,'cuadmm')
        % keep the work folder, so cuadmm.log (the residual trajectory) is
        % returned; its problem files are deleted below
        wd = fullfile(tempdir,['cr_' tag]);
        st.sos_opts.params = struct('tol',caps.tol,'maxit',caps.maxit,'timeout',caps.timeout, ...
                                    'workdir',wd,'keep',true);
        % another cuADMM build, e.g. '~/cuADMM_chol/cuadmm_superkeep.sh'
        if isfield(caps,'exe'),  st.sos_opts.params.exe = caps.exe;  end
    end
    if isfield(caps,'dwplus') && caps.dwplus ~= 0
        d = st.sop.dw_feas(:)';   d(end+1:3) = d(end);   % one entry per dimension
        d(meta.dim) = d(meta.dim) + caps.dwplus;   st.sop.dw_feas = d;
    end
    row.dwplus = getf(caps,'dwplus');
    if isfield(caps,'noraise') && caps.noraise          % the first pass alone
        st.sop.max_raise_feas = 0;   st.sop.max_raise = 0;
    end
    nout = abs(nargout(ex));   out = cell(1,nout);
    t0 = tic;   [out{1:nout}] = feval(ex,PIE,st,args{:});   row.t_exec = toc(t0);
    prog = out{1};
    for k = 2:nout                      % the gain: first numeric scalar output
        if isnumeric(out{k}) && isscalar(out{k}),  row.gam = double(out{k});  break;  end
    end
    for k = nout:-1:2                   % the executive's info struct
        if isstruct(out{k}) && isfield(out{k},'status')
            row.status = char(string(out{k}.status));
            if isfield(out{k},'hist'),  row.passes = numel(out{k}.hist);  end
            break
        end
    end
    S = shape(prog);
    row.m = S.m;  row.Kf = S.Kf;  row.nblk = numel(S.Ks);  row.Nmax = max([S.Ks 0]);
    row.Ks = mat2str(S.Ks);  row.nnzAt = S.nnzAt;
    if isfield(prog,'solinfo') && isfield(prog.solinfo,'info')
        I = prog.solinfo.info;
        row.relres = getf(I,'relres');  row.eta = getf(I,'eta');  row.numerr = getf(I,'numerr');
        row.iter = getf(I,'iter');      row.cpusec = getf(I,'cpusec');
        tm = getf(I,'timing');  if numel(tm)==2,  row.t_setup = tm(1);  row.t_solve = tm(2);  end
        if isfield(I,'cuadmm')
            row.cu_pinf = getf(I.cuadmm,'pinf');  row.cu_dinf = getf(I.cuadmm,'dinf');
            row.cu_gap = getf(I.cuadmm,'relgap'); row.converged = double(getf(I.cuadmm,'converged'));
            if isfield(I.cuadmm,'log') && ~isempty(I.cuadmm.log)     % the residual trajectory
                fid = fopen(fullfile(res,[tag '_cuadmm.log']),'w');  fprintf(fid,'%s',I.cuadmm.log);  fclose(fid);
            end
        end
    end
catch ME
    row.err = strrep(strrep(ME.message,newline,' '),sprintf('\t'),' ');
    if isempty(row.err), row.err = ME.identifier; end
end
% cuADMM's log into results, then the work folder (GBs of text) removed,
% unless caps.keepdir (a dump for CR_FILL)
if exist('wd','var') && ~isempty(wd) && exist(wd,'dir')
    lg = fullfile(wd,'cuadmm.log');
    if exist(lg,'file'),  copyfile(lg,fullfile(res,[tag '_cuadmm.log']));  end
    D = dir(wd);  row.workdir_MB = sum([D.bytes])/2^20;
    if ~(isfield(caps,'keepdir') && caps.keepdir),  rmdir(wd,'s');  end
end
row.t_end = posixtime(datetime('now'));
% append the row
f = fullfile(res,'runs.tsv');   fn = fieldnames(row);
if ~exist(f,'file')
    fid = fopen(f,'w');  fprintf(fid,'%s\n',strjoin(fn,sprintf('\t')));  fclose(fid);
end
vals = cellfun(@(k) val2str(row.(k)),fn,'UniformOutput',false);
fid = fopen(f,'a');  fprintf(fid,'%s\n',strjoin(vals,sprintf('\t')));  fclose(fid);
save(fullfile(res,[tag '.mat']),'row');
fprintf('CR %s | %s %s %s | m %g Ks %s nnz %g | t_exec %.1f s | status %s gam %.6g relres %.2e eta %.2e it %g | %s\n', ...
    tag,id,ex,solver,row.m,row.Ks,row.nnzAt,row.t_exec,row.status,row.gam,row.relres,row.eta,row.iter,row.err);
end

function S = shape(prog)
% the SDP sossolve hands the solver: equality rows, free variables, PSD
% block sizes and nonzeros of At (the cone order of sossolve)
m = 0;  nnzAt = 0;
for i = 1:prog.expr.num
    m = m + numel(prog.expr.b{i});  nnzAt = nnzAt + nnz(prog.expr.At{i});
end
Kf = prog.var.idx{1}-1;  Ks = [];
for i = 1:prog.var.num
    sz = prog.var.idx{i+1}-prog.var.idx{i};
    switch prog.var.type{i}
        case 'poly', Kf = Kf + sz;
        case 'sos',  Ks(end+1) = sqrt(sz);  %#ok<AGROW>
    end
end
for i = 1:prog.extravar.num
    Ks(end+1) = sqrt(prog.extravar.idx{i+1}-prog.extravar.idx{i});  %#ok<AGROW>
end
S = struct('m',m,'Kf',Kf,'Ks',Ks(:)','nnzAt',nnzAt);
end

function v = getf(s,f)
% field F of struct S as a double, NaN when absent or empty
v = NaN;
if isstruct(s) && isfield(s,f) && ~isempty(s.(f)),  v = s.(f);  end
if islogical(v),  v = double(v);  end
end

function s = val2str(v)
% a TSV cell
if ischar(v) || isstring(v),  s = char(v);
elseif isnumeric(v) && isscalar(v),  s = num2str(v,'%.6g');
else,  s = mat2str(v);  end
end
