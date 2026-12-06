function t56_lift(label)
% T56_LIFT(LABEL): is the certified 2-variable certificate of e2_dde, lifted
% by s1, a certificate of the 3-variable program of e3_dde? The 'Q' form of
% PIETOOLS_stability built by hand with its calls and options (first pass,
% epneg 0), at the settings of 43: deg_Q [1 2 2], dD 0, cap_inc 'auto'.
%   1. e2: build, solve, Q2 = solved Q.
%   2. T3 - lift(T2), A3 - lift(A2): the converter in 3 vs 2 variables.
%   3. E3 = T3'*Q3 - Q3'*T3, Q3 = lift(Q2): composition and adjoint in 3 vars.
%   4. e3 with Q free (the refusal), then with Q fixed to Q3 by lpi_eq, and
%      with Q fixed and only one of the two inequalities.
% Export of HEAD 1ab117f4 (head/). MMP, 12/04/2026.
here = fileparts(fileparts(mfilename('fullpath')));
diary(fullfile(here,'logs',[label '_diary.log']));
p = strsplit(path,pathsep);
p = p(startsWith(lower(p),lower('C:\Users\mpeet\OneDrive\Documents\GitHub\PIETOOLS')));
if ~isempty(p),  rmpath(p{:});  end
run(fullfile(here,'head','PIETOOLS','pietools_path_update.m'));
addpath(fullfile(here,'tools'));
evalin('base','silent_initialize_pde = true;');

% 1. e2: solve, keep Q
[pie2,st2] = mk(2);
[prog2,Q2m] = build(pie2,st2,'both',[]);
prog2 = lpisolve(prog2,st2.sos_opts);   cl2 = lpi_classify(prog2,[]);
fprintf('RESULT e2 Q free: %s, eta %.2e, dvars %d\n',cl2.status,geteta(cl2),numel(prog2.decvartable));
Q2 = getsol_lpivar(prog2,Q2m);

% 2. the PIE in 3 variables against the lifted PIE in 2
[pie3,st3] = mk(3);
d3 = pie3.dom(1,:);         % s1 on [0,pi]
fprintf('RESULT T3 - lift(T2): max coef %.3e (max coef of T3 %.3e)\n',cmax(pie3.T - lift_s1(pie2.T,d3)),cmax(pie3.T));
fprintf('RESULT A3 - lift(A2): max coef %.3e (max coef of A3 %.3e)\n',cmax(pie3.A - lift_s1(pie2.A,d3)),cmax(pie3.A));

% 3. symmetry of T3'*Q3 for the lifted certificate
Q3 = lift_s1(Q2,d3);
E3 = pie3.T'*Q3 - Q3'*pie3.T;   E2 = pie2.T'*Q2 - Q2'*pie2.T;
fprintf('RESULT E2 = T2''Q2 - Q2''T2: max coef %.3e;  E3 = T3''Q3 - Q3''T3: max coef %.3e (T3''Q3 %.3e)\n', ...
    cmax(E2),cmax(E3),cmax(pie3.T'*Q3));
D3l = pie3.A'*Q3 + Q3'*pie3.A;   D2 = pie2.A'*Q2 + Q2'*pie2.A;
fprintf('RESULT D3(Q3) - lift(D2(Q2)): max coef %.3e (D3 %.3e)\n',cmax(D3l - lift_s1(D2,d3)),cmax(D3l));

% 4. the 3-variable program: Q free; Q fixed to Q3; Q fixed with one inequality
runs = {'Q free','both',[]; 'Q fixed = lift(Q2)','both',Q3; 'Q fixed, P inequality only','P',Q3; 'Q fixed, D inequality only','D',Q3};
for k = 1:size(runs,1)
    t0 = tic;
    [prog3,~] = build(pie3,st3,runs{k,2},runs{k,3});
    prog3 = lpisolve(prog3,st3.sos_opts);   cl3 = lpi_classify(prog3,[]);
    fprintf('RESULT e3 %-28s %s, eta %.2e, dvars %d, %.1f s\n',runs{k,1},cl3.status,geteta(cl3),numel(prog3.decvartable),toc(t0));
end
diary off
end

function [PIE,st] = mk(nv)
% The PIE (containers, exec_pie) and the settings of 43 in dimension nv
[PDE_t,st] = feval(sprintf('e%d_dde',nv),0,{});
st.sop.deg_Q{nv} = [1 2 2];     st.lpi.ineq.dD = 0;     st.lpi.ineq.cap_inc = 'auto';
PDE = initialize_PIETOOLS_PDE(PDE_t,true);  PIE = convert_PIETOOLS_PDE(PDE);   PIE = exec_pie(PIE);
st = exec_sop_settings(st);
end

function [prog,Qm] = build(PIE,st,which,Qfix)
% The 'Q' form of PIETOOLS_stability (lines 293-390, first pass, epneg 0);
% WHICH: 'both', 'P' or 'D' inequality; QFIX: [] or the numeric Q imposed
tl = exec_tools(PIE,st);    st.sop = tl.sop;    nv = tl.nv;
eppos = tl.eppos;   if ~isempty(st.sop.eppos_stab),  eppos(:) = st.sop.eppos_stab;  end
qdeg = st.sop.deg_Q;    if isempty(qdeg),   qdeg = st.lpi.var.deg;  end
if ~iscell(qdeg),   qdeg = {qdeg};  end
q = qdeg{min(nv,end)};
Tm = PIE.T;     Am = PIE.A;
prog = lpiprogram(PIE.vars(:,1),PIE.vars(:,2),PIE.dom,st);
[prog,Qm] = lpivar(prog,Tm,q);
if ~isempty(Qfix),  prog = lpi_eq(prog,Qm - Qfix);  end
prog = lpi_eq(prog,Tm'*Qm - Qm'*Tm);
Pm = 0.5*(Tm'*Qm + Qm'*Tm);
if any(strcmp(which,{'both','P'}))
    o = struct('dw',0,'margin',st.sop.margin,'cap',tl.capfor(Pm));
    prog = lpi_ineq(prog,Pm - min(eppos(min(2,end):end))*(Tm'*Tm),o);
end
if any(strcmp(which,{'both','D'}))
    Dm = Am'*Qm + Qm'*Am;
    o = struct('dw',0,'margin',st.sop.margin,'cap',tl.capfor(Dm));
    prog = lpi_ineq(prog,-Dm,o);
end
end

function m = cmax(P)
% Largest absolute coefficient over the blocks and parameter cells
m = 0;
for k = 1:numel(P.C)
    B = P.C{k};     if isempty(B),  continue,   end
    for g = 1:numel(B.params)
        X = B.params{g};    if ~isempty(X),  m = max(m,full(max(abs(X(:)))));  end
    end
end
end

function e = geteta(cl)
e = NaN;    if isfield(cl,'eta'),  e = cl.eta;  end
end
