function t56_capm(label)
% T56_CAPM(LABEL): the 'Q' form of PIETOOLS_stability built with its own
% calls (as t56_cap, build) on E3HU, E3H or E56U with slack caps set by hand:
% token cXYZ gives cap [X Y Z] (s1 s2 s3) to both inequalities; cnone no
% cap. Tokens qs2, qs12, dD0, capauto, flip as in t56_exec. MMP, 12/06/2026.
here = fileparts(fileparts(mfilename('fullpath')));
diary(fullfile(here,'logs',[label '_diary.log']));
p = strsplit(path,pathsep);
p = p(startsWith(lower(p),lower('C:\Users\mpeet\OneDrive\Documents\GitHub\PIETOOLS')));
if ~isempty(p),  rmpath(p{:});  end
run(fullfile(here,'head','PIETOOLS','pietools_path_update.m'));
addpath(fullfile(here,'tools'));
evalin('base','silent_initialize_pde = true;');
v = strsplit(label,'_');
f = v{find(ismember(v,{'e3hu','e3h','e56u','e56'}),1)};
if any(strcmp(v,'stop')),  addpath(fullfile(here,'shadow'));  end
[PDE_t,st] = feval(f,0,{},any(strcmp(v,'flip')));
bv = struct();
if any(strcmp(v,'qs2')),   bv = struct('s2',struct('int',[2 2]));  end
if any(strcmp(v,'qs12')),  bv = struct('s1',struct('int',[2 2]),'s2',struct('int',[2 2]));  end
q = st.sop.deg_Q{3};
if ~isempty(fieldnames(bv)),  q = struct('mult',1,'int',[1 1],'out',1,'in',1,'byvar',bv);  end
if any(strcmp(v,'dD0')),  st.lpi.ineq.dD = 0;  end
if any(strcmp(v,'capauto')),  st.lpi.ineq.cap_inc = 'auto';  end
cap = [];  capPh = [];  capDh = [];   % cXYZ both; pXYZ the P, dXYZ the D inequality
isc = @(s,c) numel(s)==4 && s(1)==c && all(isstrprop(s(2:end),'digit'));
k = find(cellfun(@(s) isc(s,'c'),v),1);  if ~isempty(k),  cap = double(v{k}(2:4)) - 48;  end
k = find(cellfun(@(s) isc(s,'p'),v),1);  if ~isempty(k),  capPh = double(v{k}(2:4)) - 48;  end
k = find(cellfun(@(s) isc(s,'d'),v),1);  if ~isempty(k),  capDh = double(v{k}(2:4)) - 48;  end
if isempty(capPh),  capPh = cap;  end
if isempty(capDh),  capDh = cap;  end
PDE = initialize_PIETOOLS_PDE(PDE_t,true);  PIE = convert_PIETOOLS_PDE(PDE);   PIE = exec_pie(PIE);
st = exec_sop_settings(st);
t0 = tic;
try
    tl = exec_tools(PIE,st);    st.sop = tl.sop;
    eppos = tl.eppos;   if ~isempty(st.sop.eppos_stab),  eppos(:) = st.sop.eppos_stab;  end
    Tm = PIE.T;     Am = PIE.A;
    prog = lpiprogram(PIE.vars(:,1),PIE.vars(:,2),PIE.dom,st);
    [prog,Qm] = lpivar(prog,Tm,q);
    prog = lpi_eq(prog,Tm'*Qm - Qm'*Tm);
    XP = 0.5*(Tm'*Qm + Qm'*Tm) - min(eppos(min(2,end):end))*(Tm'*Tm);
    XD = -(Am'*Qm + Qm'*Am);
    capP = laycap(XP,Tm.vars,capPh);  capD = laycap(XD,Tm.vars,capDh);
    [prog,~,liP] = lpi_ineq(prog,XP,struct('dw',0,'margin',st.sop.margin,'cap',capP));
    [prog,~,liD] = lpi_ineq(prog,XD,struct('dw',0,'margin',st.sop.margin,'cap',capD));
    prog = lpisolve(prog,st.sos_opts);  cl = lpi_classify(prog,[]);
    fprintf('RESULT %s: %s, eta %.2e | cap P [%s] D [%s] | N P [%s] D [%s] | %d dvars, %.1f s\n',label, ...
        cl.status,cl.eta,num2str(capP),num2str(capD),num2str(liP.N),num2str(liD.N),numel(prog.decvartable),toc(t0));
catch ME
    fprintf('RESULT %s: ERROR %s (%s), %.1f s\n',label,ME.message,ME.identifier,toc(t0));
end
diary off
end

function c = laycap(X,tv,cap)
% the cap [s1 s2 s3] laid over the variables of the target X (as cap_for)
c = [];     if isempty(cap),  return,  end
[ok,ix] = ismember(X.vars,tv);  c = inf(1,numel(X.vars));   c(ok) = cap(ix(ok));
end
