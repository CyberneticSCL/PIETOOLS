function t56_slack(label)
% T56_SLACK(LABEL): with Q fixed to the certified 2-variable certificate
% (e2) and to its lift by s1 (e3), which slack options let each inequality
% of the 'Q' form hold? Prints the degrees lpi_ineq reads (D, w per
% direction, Gram sizes) and the solver status, for the P inequality
% (P - eppos T'T >= 0) and the D inequality (-D >= 0) separately.
% Export of HEAD 1ab117f4 (head/). MMP, 12/04/2026.
here = fileparts(fileparts(mfilename('fullpath')));
diary(fullfile(here,'logs',[label '_diary.log']));
p = strsplit(path,pathsep);
p = p(startsWith(lower(p),lower('C:\Users\mpeet\OneDrive\Documents\GitHub\PIETOOLS')));
if ~isempty(p),  rmpath(p{:});  end
run(fullfile(here,'head','PIETOOLS','pietools_path_update.m'));
addpath(fullfile(here,'tools'));
evalin('base','silent_initialize_pde = true;');

[pie2,st2] = mk(2);     [pie3,st3] = mk(3);
[prog2,Q2m] = build(pie2,st2,'both',[],struct());
prog2 = lpisolve(prog2,st2.sos_opts);   cl = lpi_classify(prog2,[]);
fprintf('CHK e2 Q free: %s eta %.2e\n',cl.status,cl.eta);
Q2 = getsol_lpivar(prog2,Q2m);  Q3 = lift_s1(Q2,pie3.dom(1,:));

V = {'default',struct();
     'cap none',struct('cap',[]);
     'wmin 2',struct('wmin',2);
     'wmin 2, cap none',struct('wmin',2,'cap',[]);
     'dD 1',struct('dD',1);
     'dD 2, cap none',struct('dD',2,'cap',[]);
     'wcross 1',struct('wcross',1);
     'wcross 2, cap none',struct('wcross',2,'cap',[]);
     'psatz none',struct('psatz','none');
     'wmin 2 dD 1 wcross 1 cap none',struct('wmin',2,'dD',1,'wcross',1,'cap',[])};
for side = {'P','D'}
    for k = 1:size(V,1)
        for nv = [2 3]
            if nv==2,  pie = pie2;  st = st2;  Qf = Q2;  else,  pie = pie3;  st = st3;  Qf = Q3;  end
            t0 = tic;
            try
                [prog,~,li] = build(pie,st,side{1},Qf,V{k,2});
                prog = lpisolve(prog,st.sos_opts);  cl = lpi_classify(prog,[]);
                dg = li.degrees;
                fprintf('RESULT %s %-32s nv %d: %-10s eta %.1e | D [%s] w [%s] N [%s] terms [%s] | %d dvars %.1f s\n', ...
                    side{1},V{k,1},nv,cl.status,cl.eta,num2str(dg.D(:)'),num2str(dg.w(:)'),num2str(li.N(:)'), ...
                    num2str(li.terms.codes(:)'),numel(prog.decvartable),toc(t0));
            catch ME
                fprintf('RESULT %s %-32s nv %d: ERROR %s\n',side{1},V{k,1},nv,ME.message);
            end
        end
    end
end
diary off
end

function [PIE,st] = mk(nv)
[PDE_t,st] = feval(sprintf('e%d_dde',nv),0,{});
st.sop.deg_Q{nv} = [1 2 2];     st.lpi.ineq.dD = 0;     st.lpi.ineq.cap_inc = 'auto';
PDE = initialize_PIETOOLS_PDE(PDE_t,true);  PIE = convert_PIETOOLS_PDE(PDE);   PIE = exec_pie(PIE);
st = exec_sop_settings(st);
end

function [prog,Qm,li] = build(PIE,st,which,Qfix,extra)
% The 'Q' form of PIETOOLS_stability (first pass, epneg 0); WHICH 'both',
% 'P' or 'D'; QFIX [] or the numeric Q imposed; EXTRA fields merged into
% the options of the inequality; LI the info of the last lpi_ineq
tl = exec_tools(PIE,st);    st.sop = tl.sop;    nv = tl.nv;
eppos = tl.eppos;   if ~isempty(st.sop.eppos_stab),  eppos(:) = st.sop.eppos_stab;  end
qdeg = st.sop.deg_Q;    if isempty(qdeg),   qdeg = st.lpi.var.deg;  end
if ~iscell(qdeg),   qdeg = {qdeg};  end
q = qdeg{min(nv,end)};
Tm = PIE.T;     Am = PIE.A;     li = [];
prog = lpiprogram(PIE.vars(:,1),PIE.vars(:,2),PIE.dom,st);
[prog,Qm] = lpivar(prog,Tm,q);
if ~isempty(Qfix),  prog = lpi_eq(prog,Qm - Qfix);  end
prog = lpi_eq(prog,Tm'*Qm - Qm'*Tm);
Pm = 0.5*(Tm'*Qm + Qm'*Tm);
if any(strcmp(which,{'both','P'}))
    o = mrg(struct('dw',0,'margin',st.sop.margin,'cap',tl.capfor(Pm)),extra);
    [prog,~,li] = lpi_ineq(prog,Pm - min(eppos(min(2,end):end))*(Tm'*Tm),o);
end
if any(strcmp(which,{'both','D'}))
    Dm = Am'*Qm + Qm'*Am;
    o = mrg(struct('dw',0,'margin',st.sop.margin,'cap',tl.capfor(Dm)),extra);
    [prog,~,li] = lpi_ineq(prog,-Dm,o);
end
end

function o = mrg(o,e)
f = fieldnames(e);
for k = 1:numel(f),  o.(f{k}) = e.(f{k});  end
end
