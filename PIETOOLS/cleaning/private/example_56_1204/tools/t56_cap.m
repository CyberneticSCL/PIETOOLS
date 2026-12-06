function t56_cap(label)
% T56_CAP(LABEL): the 'Q' form of PIETOOLS_stability (settings of 43, Q
% free) on e3_dde and e2_dde with three rules for the slack cap opts.cap:
%   'T'    tl.capfor(X) = Jmax(T) + cap_delta + 2(len_a-1) (exec_tools, now);
%   'own'  max(Jmax(X),0) + cap_delta: the largest kernel degree of the
%          target X itself, what a cap must span to carry X (get_lift_degs);
%   'none' no cap.
%   'Tq'   the T rule raised to the integral degree of Q plus cap_delta
%          where the T rule is lower (LABEL token Tq);
%   'Tint' as 'Tq' in the directions where T integrates only (token Tint).
% MMP, 12/04/2026.
here = fileparts(fileparts(mfilename('fullpath')));
diary(fullfile(here,'logs',[label '_diary.log']));
p = strsplit(path,pathsep);
p = p(startsWith(lower(p),lower('C:\Users\mpeet\OneDrive\Documents\GitHub\PIETOOLS')));
if ~isempty(p),  rmpath(p{:});  end
run(fullfile(here,'head','PIETOOLS','pietools_path_update.m'));
addpath(fullfile(here,'tools'));
evalin('base','silent_initialize_pde = true;');
v = strsplit(label,'_');
rules = {'T','own','none'};
if any(strcmp(v,'ownonly')),  rules = {'own'};  end
if any(strcmp(v,'Tq')),  rules = {'Tq'};  end
if any(strcmp(v,'Tint')),  rules = {'Tint'};  end
if any(strcmp(v,'Tint2')),  rules = {'Tint2'};  end
lightonly = any(strcmp(v,'light'));     % token light: the light tier, e3 only
cases = {3,2};  if lightonly,  cases = {3};  end
for c = 1:numel(cases)
    nv = cases{c};
    [PDE_t,st] = feval(sprintf('e%d_dde',nv),0,{});
    if ~lightonly,  st.sop.deg_Q{nv} = [1 2 2];  st.lpi.ineq.dD = 0;  st.lpi.ineq.cap_inc = 'auto';  end
    PDE = initialize_PIETOOLS_PDE(PDE_t,true);  PIE = convert_PIETOOLS_PDE(PDE);   PIE = exec_pie(PIE);
    st = exec_sop_settings(st);
    for r = 1:numel(rules)
        t0 = tic;
        try
            [prog,info] = build(PIE,st,rules{r});
            prog = lpisolve(prog,st.sos_opts);  cl = lpi_classify(prog,[]);
            fprintf('RESULT nv %d cap %-5s %-10s eta %.2e | cap P [%s] D [%s] | N P [%s] D [%s] | %d dvars, %.1f s\n', ...
                nv,rules{r},cl.status,cl.eta,num2str(info.capP),num2str(info.capD),num2str(info.NP),num2str(info.ND), ...
                numel(prog.decvartable),toc(t0));
        catch ME
            fprintf('RESULT nv %d cap %-5s ERROR %s\n',nv,rules{r},ME.message);
        end
    end
end
diary off
end

function [prog,info] = build(PIE,st,rule)
tl = exec_tools(PIE,st);    st.sop = tl.sop;    nv = tl.nv;
eppos = tl.eppos;   if ~isempty(st.sop.eppos_stab),  eppos(:) = st.sop.eppos_stab;  end
q = st.sop.deg_Q{min(nv,end)};
cd = 0;     if isfield(tl.sop,'cap_delta') && ~isempty(tl.sop.cap_delta) && ~isnan(tl.sop.cap_delta),  cd = tl.sop.cap_delta;  end
Tm = PIE.T;     Am = PIE.A;
prog = lpiprogram(PIE.vars(:,1),PIE.vars(:,2),PIE.dom,st);
[prog,Qm] = lpivar(prog,Tm,q);
prog = lpi_eq(prog,Tm'*Qm - Qm'*Tm);
Pm = 0.5*(Tm'*Qm + Qm'*Tm);     XP = Pm - min(eppos(min(2,end):end))*(Tm'*Tm);
Dm = Am'*Qm + Qm'*Am;           XD = -Dm;
capP = capof(rule,tl,Pm,XP,cd,q,Tm);    capD = capof(rule,tl,Dm,XD,cd,q,Tm);
[prog,~,liP] = lpi_ineq(prog,XP,struct('dw',0,'margin',st.sop.margin,'cap',capP));
[prog,~,liD] = lpi_ineq(prog,XD,struct('dw',0,'margin',st.sop.margin,'cap',capD));
info = struct('capP',capP,'capD',capD,'NP',liP.N,'ND',liD.N);
end

function c = capof(rule,tl,X0,X,cd,q,Tm)
switch rule
    case 'T',       c = tl.capfor(X0);
    case 'none',    c = [];
    case 'own'
        if isempty(tl.capfor(X0)),  c = [];  return,  end   % no cap in this dimension
        [~,~,di] = get_lift_degs(X,struct());   c = max(di.Jmax,0) + cd;
    case 'Tq'     % T rule, raised to the integral degree of Q where T is lower
        c = tl.capfor(X0);  if isempty(c),  return,  end
        if isnumeric(q) && numel(q)==3,  qi = max(q(2:3));  elseif isnumeric(q),  qi = max(q);  else,  qi = max(q.int);  end
        c = max(c,qi + cd);
    case 'Tint2'  % as 'Tint' with the floor 2 + cap_delta, whatever the degree of Q
        c = tl.capfor(X0);  if isempty(c),  return,  end
        [tv,ti] = intdirs(Tm);  [ok,ix] = ismember(X0.vars,tv);
        r = false(size(c));     r(ok) = ti(ix(ok));     c(r) = max(c(r),2 + cd);
    case 'Tint'   % as 'Tq', in the directions where T integrates only
        c = tl.capfor(X0);  if isempty(c),  return,  end
        if isnumeric(q) && numel(q)==3,  qi = max(q(2:3));  elseif isnumeric(q),  qi = max(q);  else,  qi = max(q.int);  end
        [tv,ti] = intdirs(Tm);
        [ok,ix] = ismember(X0.vars,tv);
        r = false(size(c));     r(ok) = ti(ix(ok));
        c(r) = max(c(r),qi + cd);
end
end

function [tv,ti] = intdirs(T)
% The directions of T (its registry TV) in which a block integrates: a
% nonzero cell with gamma_d = 2 or 3, or d on one side of the block only.
tv = T.vars;    ti = false(1,numel(tv));
for k = 1:numel(T.C)
    B = T.C{k};     if isempty(B),  continue,   end
    vo = B.vars.out;    vi = B.vars.in;     S3 = intersect(vo,vi,'stable');
    ti = ti | ismember(tv,setxor(vo,vi));
    n3 = numel(S3);
    for g = 1:numel(B.params)
        X = B.params{g};    if isempty(X) || ~any(X(:)),  continue,  end
        gam = ones(1,n3);   r = g-1;
        for t = 1:n3,  gam(t) = mod(r,3)+1;  r = floor(r/3);  end   % direction 1 fastest
        ti = ti | ismember(tv,S3(gam>1));
    end
end
end
