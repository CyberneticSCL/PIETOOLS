function t56_exec(label)
% T56_EXEC(LABEL): PIETOOLS_stability(PIE,st,'Q') of the export head/ (HEAD
% 1ab117f4 with the slack-cap fix of 12/04 in exec_tools and
% PIETOOLS_stability; tree 'orig' = the unpatched copies *.orig) on:
%   e3, e2   the scalar delay equation over 2 / 1 trivial directions, the
%            settings of 43 (deg_Q [1 2 2], dD 0, cap_inc 'auto');
%   56       example 56 as shipped (light), or with the tokens q122 (deg_Q{3}
%            [1 2 2]), dD0, dD1, capauto (cap_inc 'auto');
%   flip     56 with the feedback sign flipped (unstable): must refuse;
%   ex73, ex74  the 3-D library examples in the form 'Q' (damped wave,
%            transport with reaction), as shipped;
%   orig     the unpatched exec_tools and PIETOOLS_stability;
%   psnone   psatz{3} 'none': the plain slack term only;
%   capQ     sop.cap_Q true (the opt-in cap of 12/04);
%   qs3      deg_Q{3}: degree 1, integral degree 2 in s3 only (lpivar byvar);
%   stop     stop before the solver (shadow Sedumi2Mosek: SDP size).
% LABEL tokens joined by '_'. MMP, 12/04/2026.
here = fileparts(fileparts(mfilename('fullpath')));
diary(fullfile(here,'logs',[label '_diary.log']));
v = strsplit(label,'_');
p = strsplit(path,pathsep);
p = p(startsWith(lower(p),lower('C:\Users\mpeet\OneDrive\Documents\GitHub\PIETOOLS')));
if ~isempty(p),  rmpath(p{:});  end
H = fullfile(here,'head','PIETOOLS');
run(fullfile(H,'pietools_path_update.m'));
addpath(fullfile(here,'tools'));
if any(strcmp(v,'orig'))        % the unpatched executive and tools, ahead on the path
    od = fullfile(here,'orig');     if ~exist(od,'dir'),  mkdir(od);  end
    copyfile(fullfile(H,'executives','utility_functions','exec_tools.m.orig'),fullfile(od,'exec_tools.m'));
    copyfile(fullfile(H,'executives','PIETOOLS_stability.m.orig'),fullfile(od,'PIETOOLS_stability.m'));
    addpath(od);
end
if any(strcmp(v,'stop')),  addpath(fullfile(here,'shadow'));  end
fprintf('## %s\n## %s\n## %s\n',which('PIETOOLS_stability'),which('exec_tools'),which('Sedumi2Mosek'));
evalin('base','silent_initialize_pde = true;');
nv = 3;     % variables of the PIE: the entry of deg_Q set by q122, qs3
if any(strcmp(v,'e3hu')) || any(strcmp(v,'e56u'))     % the unit-box copies (light; 12/06)
    [PDE_t,st] = feval(v{find(ismember(v,{'e3hu','e56u'}),1)},0,{},any(strcmp(v,'flip')));
    if any(strcmp(v,'q122')),  st.sop.deg_Q{nv} = [1 2 2];  end
elseif any(strcmp(v,'e3h')) || any(strcmp(v,'e2h'))   % heat in s2, delay in s3 (light; 12/06)
    if any(strcmp(v,'e2h')),  nv = 2;  end
    [PDE_t,st] = feval(sprintf('e%dh',nv),0,{},any(strcmp(v,'flip')));
    if any(strcmp(v,'q122')),  st.sop.deg_Q{nv} = [1 2 2];  end
elseif any(strcmp(v,'ex73')) || any(strcmp(v,'ex74'))     % the 3-D library examples in the form 'Q'
    if any(strcmp(v,'ex73')),  [PDE_t,st] = PIETOOLS_PDE_Ex_3D_Damped_Wave_Eq(0,{});
    else,                      [PDE_t,st] = PIETOOLS_PDE_Ex_3D_Transport_Reaction_Eq(0,{});  end
elseif any(strcmp(v,'e3')) || any(strcmp(v,'e2'))
    nv = 3;     if any(strcmp(v,'e2')),  nv = 2;  end
    [PDE_t,st] = feval(sprintf('e%d_dde',nv),0,{});
    if ~any(strcmp(v,'light'))      % token light: the light tier as the copies set it
        st.sop.deg_Q{nv} = [1 2 2];     st.lpi.ineq.dD = 0;     st.lpi.ineq.cap_inc = 'auto';
    end
else
    pr = {};    if any(strcmp(v,'flip')),  pr = {};  end
    [PDE_t,st] = PIETOOLS_PDE_Ex_2D_Delayed_Heat_Eq_Fridman(0,pr);
    if any(strcmp(v,'flip'))     % the feedback +x2(s3=tau) in place of -x2(s3=tau)
        PDE_t = e56_flipped();
    end
    if any(strcmp(v,'q122')),  st.sop.deg_Q{3} = [1 2 2];  end
end
if any(strcmp(v,'dD0')),  st.lpi.ineq.dD = 0;  end     % every case
if any(strcmp(v,'dD1')),  st.lpi.ineq.dD = 1;  end
if any(strcmp(v,'capauto')),  st.lpi.ineq.cap_inc = 'auto';  end
if any(strcmp(v,'psnone')),  st.lpi.ineq.psatz{3} = 'none';  end     % the plain slack term only
if any(strcmp(v,'capQ')),  st.sop.cap_Q = true;  end      % slack caps span Q where T integrates
if any(strcmp(v,'cd1')),  st.sop.cap_delta = [NaN NaN 1];  end     % caps Jmax(T) + 1 (12/06)
if any(strcmp(v,'qs3'))     % Q of degree 1, integral degree 2 in s3 only (lpivar byvar)
    st.sop.deg_Q{nv} = struct('mult',1,'int',[1 1],'out',1,'in',1,'byvar',struct('s3',struct('int',[2 2])));
end
bv = struct();      % qs2, qs12, qs23: integral degree 2 in s2; s1 and s2; s2 and s3 (12/06)
if any(strcmp(v,'qs2')),   bv = struct('s2',struct('int',[2 2]));  end
if any(strcmp(v,'qs12')),  bv = struct('s1',struct('int',[2 2]),'s2',struct('int',[2 2]));  end
if any(strcmp(v,'qs23')),  bv = struct('s2',struct('int',[2 2]),'s3',struct('int',[2 2]));  end
if ~isempty(fieldnames(bv))
    st.sop.deg_Q{nv} = struct('mult',1,'int',[1 1],'out',1,'in',1,'byvar',bv);
end
PDE = initialize_PIETOOLS_PDE(PDE_t,true);  PIE = convert_PIETOOLS_PDE(PDE);
t0 = tic;
try
    [prog,~,info] = PIETOOLS_stability(PIE,st,'Q');   % outputs [prog,P,info]
    fprintf('RESULT %s: %s, certified %d, eta %.2e, %d dvars, %.1f s\n',label,info.status,info.certified, ...
        histeta(info),numel(prog.decvartable),toc(t0));
catch ME
    fprintf('RESULT %s: ERROR %s (%s), %.1f s\n',label,ME.message,ME.identifier,toc(t0));
end
diary off
end

function v = getf(s,f)
v = NaN;    if isfield(s,f) && ~isempty(s.(f)),  v = s.(f);  end
end

function PDE_t = e56_flipped()
% Example 56 (r = 2.9, tau = 0.9 tau*) with the delayed feedback +x2(s3=tau)
pvar s1 s2 s3
r = 2.9;    tau = 0.9*1.034726;
clear stateNameGenerator
x1 = pde_var([s1;s2],[0,pi;0,pi]);
x2 = pde_var([s1;s2;s3],[0,pi;0,pi;0,tau],[2;2;1]);
PDE_t = [diff(x1,'t')==diff(x1,s1,2)+diff(x1,s2,2)+r*x1+subs(x2,s3,tau);
         diff(x2,'t')==-diff(x2,s3);
         subs([x1;x2],s1,0)==0;     subs([x1;x2],s1,pi)==0;
         subs([x1;x2],s2,0)==0;     subs([x1;x2],s2,pi)==0;
         subs(x2,s3,0)==x1];
end

function e = histeta(info)
% eta of the last pass of the executive (info.hist(end).eta)
e = NaN;
if isfield(info,'hist') && ~isempty(info.hist) && isfield(info.hist(end),'eta'),  e = info.hist(end).eta;  end
end
