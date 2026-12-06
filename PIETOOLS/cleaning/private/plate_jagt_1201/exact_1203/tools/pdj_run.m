function pdj_run(label)
% PDJ_RUN(LABEL): the clamped plate of D. Jagt on origin/master (998a68cc,
% the 2025 release line), 12/03/2026. Diary logs/<LABEL>_diary.log.
%   'asis'   the script PlateEq_PIE2PDE.m as sent, verbatim (its executive
%            PIETOOLS_PIE2PDE_stability_2D_Top calls lpivar_2d_new);
%   'man...' the LPI of that executive built by hand, line by line, with
%            lpivar_2d (master) in place of lpivar_2d_new, which exists in
%            no commit of the repository; every setting as in the script
%            and in settings_PIETOOLS_stripped_2D_PIE2PDE_PlateEq_Top(1).
%            Modifiers (joined by '_'):
%              stop    shadow Sedumi2Mosek: report the SDP size, no solve;
%              fix157  LF_pos_deg.d2{3,3} = d2{2,2} (line 157 of the
%                      settings file is the no-op d2{3,3} = d2{3,3});
%              al2     alp = 0.2 (the paper) in place of 0.3;
%              ep<k>   epneg = k in place of 0;
%              v50     the export of the tag v5.0 in place of master;
%              ineq    with 'asis': variants/PlateEq_PIE2PDE_ineq.m, the
%                      script with settings(1,'lpi_ineq') at line 106, so
%                      the executive enforces T'Q >= 0 and -D >= 0 with
%                      lpi_ineq_2d_alt (degrees from degbalance_alt).
% 12/03 16:10: D. Jagt sent lpivar_2d_new, lpi_ineq_2d_alt, degbalance_alt
% (dj/), so 'asis' now reaches the solver. 'asis' saves prog.solinfo.info
% to logs/<LABEL>_info.mat: the script stops after the solve, at its line
% 139, which reads the unassigned prog_sol.
here = fileparts(fileparts(mfilename('fullpath')));
if ~exist(fullfile(here,'logs'),'dir'),  mkdir(fullfile(here,'logs'));  end
diary(fullfile(here,'logs',[label '_diary.log']));
v = strsplit(label,'_');
tree = 'master';    if any(strcmp(v,'v50')),  tree = 'v50';  end
pdj_path(any(strcmp(v,'stop')),tree);
isdiag = any(strcmp(v,'diag'));     % diag: the copy of sospsimplify that reports the rows 0 = b_i
if isdiag,  addpath(fullfile(here,'diag'));  fprintf('## sospsimplify %s\n',which('sospsimplify'));  end
% fastconv: Sedumi2Mosek of ndopvar HEAD (one pass per PSD block; the same
% prob as the master routine, isequal on 12 random SDPs, s2mtest/), whose
% row-by-row extraction is O(m*n): days at m 257k, n 16M
if any(strcmp(v,'fastconv')),  addpath(fullfile(here,'fastconv'));  fprintf('## Sedumi2Mosek %s\n',which('Sedumi2Mosek'));  end
% conv: shadow2/ runs that conversion, reports time and memory, and stops
% before mosekopt (12/03 17:30: job 3100127 died at 600 GiB with no MOSEK output)
if any(strcmp(v,'conv')),  addpath(fullfile(here,'shadow2'));  fprintf('## Sedumi2Mosek %s\n',which('Sedumi2Mosek'));  end
% task: shadow3/ runs that conversion, writes task/plate_asis.task for the
% MOSEK command-line tool, and stops (12/04: MOSEK presolve and factor log)
if any(strcmp(v,'task')),  addpath(fullfile(here,'shadow3'));  fprintf('## Sedumi2Mosek %s\n',which('Sedumi2Mosek'));  end
fprintf('--- pdj_run %s (%s), MATLAB %s, %d threads\n',label,datestr(now,'yyyy-mm-dd HH:MM:SS'),version,maxNumCompThreads);
T0 = tic;
if strcmp(v{1},'asis')
    scr = fullfile(here,'dj','PlateEq_PIE2PDE.m');
    if any(strcmp(v,'ineq')),  scr = fullfile(here,'variants','PlateEq_PIE2PDE_ineq.m');  end
    fprintf('ASIS: %s\n',scr);
    try
        run_script(scr);    % own workspace: the script starts with clear
        fprintf('ASIS: the script ran to the end.\n');
    catch ME
        fprintf('ASIS: error %s: %s\n',ME.identifier,ME.message);
        for k = 1:min(4,numel(ME.stack))
            fprintf('   at %s line %d\n',ME.stack(k).name,ME.stack(k).line);
        end
    end
    f = fullfile(here,'logs','asis_last_info.mat');      % written by run_script after a solve
    if exist(f,'file'),  movefile(f,fullfile(here,'logs',[label '_info.mat']));  fprintf('ASIS: solinfo in logs/%s_info.mat\n',label);  end
    fprintf('ASIS: %.1f s\n',toc(T0));
    diary off;  return
end

% ---- the script, option 1 (lines 5-25), and its settings (lines 106-111)
alp = 0.3;  if any(strcmp(v,'al2')),  alp = 0.2;  end
epneg = 0;
for k = 1:numel(v),  if startsWith(v{k},'ep'),  epneg = str2double(v{k}(3:end));  end,  end
pvar s1 s2 t
clear stateNameGenerator
dom = [0,1;0,1];
w1 = pde_var(1,[s1;s2],dom,[4;4]);
w2 = pde_var(1,[s1;s2],dom,[4;4]);
PDE = [diff(w1,t)==-diff(w2,s1,4)-2*diff(w2,[s1;s2],[2;2])-diff(w2,s2,4)+alp*(diff(w1,s1,2)+diff(w1,s2,2));
       diff(w2,t)==w1;
       subs([w1;w2;diff([w1;w2],s1)],s1,dom(1,1))==0;
       subs([w1;w2;diff([w1;w2],s1)],s1,dom(1,2))==0;
       subs([w1;w2;diff([w1;w2],s2)],s2,dom(2,1))==0;
       subs([w1;w2;diff([w1;w2],s2)],s2,dom(2,2))==0];
t0 = tic;   PDE = initialize(PDE);  PIE = convert(PDE);
fprintf('STEP convert: %.1f s, alp %g, epneg %g\n',toc(t0),alp,epneg);
settings = settings_PIETOOLS_stripped_2D_PIE2PDE_PlateEq_Top(1);
settings.eppos = 1e-4*ones(4,1);
settings.epneg = epneg;
settings.sos_opts.solver = 'mosek';
settings.sos_opts.simplify = true;
if any(strcmp(v,'fix157'))
    settings.LF_pos_deg.d2{3,3} = settings.LF_pos_deg.d2{2,2};
    fprintf('fix157: LF_pos_deg.d2{3,3} = d2{2,2}\n');
end

% ---- PIETOOLS_PIE2PDE_stability_2D_Top, STEP 0 (lines 47-117)
PIE = initialize(PIE);
Aop = PIE.A;    Top = PIE.T;
fprintf('Top.dim = [%s], Aop.dim = [%s]\n',num2str(Top.dim(:)'),num2str(Aop.dim(:)'));
ztol = 1e-12;
sos_opts = settings.sos_opts;
eppos = settings.eppos;     if numel(eppos)==1,  eppos = eppos*ones(4,1);  end
epneg = settings.epneg;
Qop_deg = settings.LF_deg;  Qop_opts = settings.LF_opts;
Rop_use_ineq = settings.LF_use_ineq;    Rop_deg = settings.LF_pos_deg;
Rop_use_psatz = settings.LF_use_psatz;
use_lpi_ineq = settings.use_lpi_ineq;   diff_use_psatz = settings.diff_opts.psatz;
assert(~Rop_use_ineq && ~use_lpi_ineq && all(Rop_use_psatz==0) && all(diff_use_psatz==0), ...
    'pdj:branch','the settings select a branch this reconstruction does not transcribe');
% STEP 1 (line 127)
prog = lpiprogram(PIE.vars(:,1),PIE.vars(:,2),PIE.dom);
% STEP 2 (lines 139-177): Q free, T'Q = R >= 0, Q -> Q + eppos*T
t0 = tic;
[prog, Qop] = lpivar_2d(prog, Top.dim, Qop_deg, Qop_opts);     % lpivar_2d_new in the executive
nQ = numel(prog.decvartable);
TQop = Top'*Qop;
Rop_opts.psatz = 0;     Rop_opts.exclude = zeros(1,16);     Rop_opts.sep = zeros(6,1);
Rop_opts = get_eq_opts_2D(TQop,Rop_opts,ztol);
fprintf('R opts: exclude [%s], sep [%s]\n',num2str(Rop_opts.exclude(:)'),num2str(Rop_opts.sep(:)'));
[prog, Rop] = poslpivar_2d(prog,Top.dim, Rop_deg, Rop_opts);    % 2 outputs, as the executive: a 3rd builds the Gram as a dpvar
nR = numel(prog.decvartable) - nQ;
prog = lpi_eq_2d(prog, TQop-Rop);
fprintf('STEP Q, R: %.1f s; Q %d dvars, R %d dvars (Gram %d)\n',toc(t0),nQ,nR,sqrt(nR));      % sosquadvar declares all G^2 entries
if isdiag,  fprintf('EXPR T''Q - R: %s = expr 1..%d\n',strjoin(cells22(TQop-Rop,0),' '),prog.expr.num);  ne1 = prog.expr.num;  end
np_op = Top.dim(:,1);
Ip = blkdiag(eppos(1)*eye(np_op(1)),eppos(2)*eye(np_op(2)),eppos(3)*eye(np_op(3)),eppos(4)*eye(np_op(4)));
Qop = Qop + Ip*Top;
TQop = Top'*Qop;
% STEP 3 (lines 190-197): D = A'Q + Q'A + 2 epneg T'Q
t0 = tic;
AQop = Aop'*Qop;
Dop = AQop' + AQop;
if epneg~=0,  Dop = Dop + 2*epneg*TQop;  end
Dop = clean_opvar(Dop,ztol);
fprintf('STEP D: %.1f s\n',toc(t0));
% STEP 4 (lines 212-235): -D = N >= 0 by an equality
t0 = tic;
eq_deg = settings.diff_deg;
eq_opts.psatz = 0;  eq_opts.sep = zeros(6,1);   eq_opts.exclude = zeros(1,16);
eq_opts = get_eq_opts_2D(Dop,eq_opts,ztol);
fprintf('N opts: exclude [%s], sep [%s]\n',num2str(eq_opts.exclude(:)'),num2str(eq_opts.sep(:)'));
n0 = numel(prog.decvartable);
[prog, Deop] = poslpivar_2d(prog,Dop.dim,eq_deg,eq_opts);
prog = lpi_eq_2d(prog,Deop+Dop,'symmetric');
fprintf('STEP N: %.1f s; N %d dvars (Gram %d); program %d dvars; build %.1f s\n', ...
    toc(t0),numel(prog.decvartable)-n0,sqrt(numel(prog.decvartable)-n0),numel(prog.decvartable),toc(T0));
if isdiag,  fprintf('EXPR N + D: %s = expr %d..%d\n',strjoin(cells22(Deop+Dop,1),' '),ne1+1,prog.expr.num);  end
% STEP 5 (lines 243-258)
t0 = tic;
try
    prog = lpisolve(prog,sos_opts);
catch ME
    if strcmp(ME.identifier,'pdj:stop')
        fprintf('STOP: %s (%.1f s after the build)\n',ME.message,toc(t0));
        diary off;  return
    end
    rethrow(ME);
end
in = prog.solinfo.info;
if norm(in.feasratio-1)<=.3 && ~in.numerr && ~in.pinf && ~in.dinf
    solve_val = 1;      msg = 'The System of equations was successfully solved.';
elseif norm(in.feasratio-1)<=.3 && in.numerr && ~in.pinf && ~in.dinf
    solve_val = 0.5;    msg = 'Successfully solved. However, Double-check the precision.';
elseif in.pinf || in.dinf || norm(in.feasratio+1)<=.1
    solve_val = 0;      msg = 'The System of equations was not solved.';
else
    solve_val = 0;      msg = 'Unable to definitively determine feasibility.';
end
fprintf('RESULT %s: solve_val %g (%s) feasratio %.4f pinf %d dinf %d numerr %d iter %d cpusec %.1f; solve %.1f s, total %.1f s\n', ...
    label,solve_val,msg,in.feasratio,in.pinf,in.dinf,in.numerr,in.iter,in.cpusec,toc(t0),toc(T0));
save(fullfile(here,'logs',[label '_info.mat']),'in','solve_val','Rop_opts','eq_opts');
diary off
end

function run_script(f)
% The script runs in this workspace (it starts with clear, so f is gone
% after its first line). After a solve, keep prog.solinfo.info and
% solve_val even if the script errors later (line 139 reads prog_sol).
try
    run(f);
catch ME
    if exist('prog','var') && isstruct(prog) && isfield(prog,'solinfo')
        in = prog.solinfo.info;     sv = {'in'};
        if exist('solve_val','var'),  sv{end+1} = 'solve_val';  end
        if exist('Qop','var') && exist('PIE','var')     % for the a posteriori check of T'Q = Q'T
            try
                Qsol = getsol_lpivar_2d(prog,Qop);  Tsol = PIE.T;  sv = [sv,{'Qsol','Tsol'}];
            catch ME2
                fprintf('ASIS: getsol_lpivar_2d failed: %s\n',ME2.message);
            end
        end
        save(fullfile(fileparts(fileparts(mfilename('fullpath'))),'logs','asis_last_info.mat'),sv{:});
    end
    rethrow(ME);
end
end

function lab = cells22(P,sym)
% LAB = CELLS22(P,SYM): the R22 cells of the dopvar2d P that lpi_eq_2d
% passes to soseq, in its order (lpi_eq_2d.m: i outer, j inner, cells with
% a nonzero coefficient; SYM 1: i,j <= 2, then {3,2}). P has only an
% L2[x,y] part here, so no other field adds an expression.
lab = {};   im = 3 - sym;
for i = 1:im,  for j = 1:im
    X = P.R22{i,j};
    if ~isempty(X) && any(any(X.C)),  lab{end+1} = sprintf('{%d,%d}',i,j);  end %#ok<AGROW>
end,  end
if sym && ~isempty(P.R22{3,2}) && any(any(P.R22{3,2}.C)),  lab{end+1} = '{3,2}';  end
end
