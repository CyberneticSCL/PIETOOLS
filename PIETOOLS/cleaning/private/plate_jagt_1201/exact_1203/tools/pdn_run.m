function pdn_run(label)
% PDN_RUN(LABEL): the LPI of PIETOOLS_PIE2PDE_stability_2D_Top (D. Jagt)
% for his clamped plate, built by hand with the toolbox of ndopvar HEAD
% (b4924d60, export), every setting as in PlateEq_PIE2PDE.m and in
% settings_PIETOOLS_stripped_2D_PIE2PDE_PlateEq_Top(1), 12/03/2026:
%   Q      lpivar(prog,T,3): LF_deg caps every variable at 3 and its joint
%          caps are the sums, so the monomials are those of lpivar_2d;
%   R      poslpivar_settings_2d, role 'slack', with eq_deg = LF_pos_deg:
%          the 2025 cap tables, exactly, pruned as get_eq_opts_2D prunes
%          on T'Q; T'Q - R = 0 (lpi_eq);
%   Q -> Q + 1e-4 T (Ip*Top with eppos = 1e-4 on every space);
%   D = A'Q + Q'A (+ 2 epneg T'Q); clean_opvar(D,1e-12) has no
%          container counterpart, so coefficients below 1e-12 remain;
%   N      poslpivar_settings_2d, role 'slack', with eq_deg = diff_deg,
%          pruned on D; N + D = 0 (lpi_eq, 'symmetric');
%   lpisolve with MOSEK and simplify.
% Diary logs/n_<LABEL>_diary.log. LABEL 'man' with the modifiers of
% PDJ_RUN: stop, fix157, al2, ep<k>.
here = fileparts(fileparts(mfilename('fullpath')));
if ~exist(fullfile(here,'logs'),'dir'),  mkdir(fullfile(here,'logs'));  end
diary(fullfile(here,'logs',['n_' label '_diary.log']));
v = strsplit(label,'_');
pdn_path(any(strcmp(v,'stop')));
fprintf('--- pdn_run %s (%s), MATLAB %s\n',label,datestr(now,'yyyy-mm-dd HH:MM:SS'),version);
T0 = tic;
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
assert(~settings.LF_use_ineq && ~settings.use_lpi_ineq && all(settings.LF_use_psatz==0) ...
    && all(settings.diff_opts.psatz==0),'pdn:branch','the settings select a branch not transcribed');
PIE = initialize(PIE);
Aop = PIE.A;    Top = PIE.T;
prog = lpiprogram(PIE.vars(:,1),PIE.vars(:,2),PIE.dom);
% Q free, T'Q = R >= 0
t0 = tic;
[prog,Qop] = lpivar(prog,Top,3);
nQ = numel(prog.decvartable);
TQop = Top'*Qop;
o0 = struct('exclude',zeros(1,16),'sep',zeros(1,6),'psatz',0);
st0 = struct('is2D',1,'eq_opts',o0,'eq_use_psatz',0,'use_sosineq',0, ...
    'LF_use_psatz',0,'LF_deg_psatz',{{}},'LF_opts_psatz',{{}},'eq_deg_psatz',{{}},'eq_opts_psatz',{{}});
stR = st0;  stR.eq_deg = settings.LF_pos_deg;
[prog,Rop] = poslpivar_settings_2d(prog,TQop,stR,'slack','out',PIE);
nR = numel(prog.decvartable) - nQ;
prog = lpi_eq(prog,TQop-Rop);
fprintf('STEP Q, R: %.1f s; Q %d dvars, R %d dvars\n',toc(t0),nQ,nR);
Qop = Qop + 1e-4*Top;
TQop = Top'*Qop;
% D = A'Q + Q'A (+ 2 epneg T'Q)
t0 = tic;
AQop = Aop'*Qop;
Dop = AQop' + AQop;
if epneg~=0,  Dop = Dop + 2*epneg*TQop;  end
fprintf('STEP D: %.1f s\n',toc(t0));
% N >= 0, N + D = 0
t0 = tic;
stN = st0;  stN.eq_deg = settings.diff_deg;
n0 = numel(prog.decvartable);
[prog,Nop] = poslpivar_settings_2d(prog,Dop,stN,'slack','out',PIE);
prog = lpi_eq(prog,Nop+Dop,'symmetric');
fprintf('STEP N: %.1f s; N %d dvars; program %d dvars; build %.1f s\n', ...
    toc(t0),numel(prog.decvartable)-n0,numel(prog.decvartable),toc(T0));
t0 = tic;
try
    prog = lpisolve(prog,settings.sos_opts);
catch ME
    if strcmp(ME.identifier,'pdj:stop')
        fprintf('STOP: %s (%.1f s after the build)\n',ME.message,toc(t0));
        diary off;  return
    end
    rethrow(ME);
end
in = prog.solinfo.info;
fprintf('RESULT n_%s: feasratio %.4f pinf %d dinf %d numerr %d iter %d cpusec %.1f; solve %.1f s, total %.1f s\n', ...
    label,in.feasratio,in.pinf,in.dinf,in.numerr,in.iter,in.cpusec,toc(t0),toc(T0));
save(fullfile(here,'logs',['n_' label '_info.mat']),'in');
diary off
end
