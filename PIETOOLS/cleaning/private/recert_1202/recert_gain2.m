function R = recert_gain2(PIE,st,deltas,label)
% R = RECERT_GAIN2(PIE,ST,DELTAS,LABEL) recertifies the H-infinity gain bound
% of the direct form 'Q' with the certificate of the solve fixed (12/02/2026;
% maintainer: recertify "by fixing the certificate values and rerunning";
% "optimizing gains tends to amplify errors. Back off on the gain slightly"):
%   1. the gain LPI, PIETOOLS_Hinf_gain_rc(PIE,ST,'Q') (the tree executive with
%      its internals returned), gives the bound gam and the storage Q;
%   2. for each back-off, Q is projected onto every equality row of the solve
%      that involves Q alone (or Q and gam, gam then fixed at its back-off):
%      T'*Q = Q'*T and the coefficients of R and K that no slack variable
%      reaches; the minimum-norm correction of its coefficients (lsqr), so these
%      rows hold to round-off (recert_gain.m projected onto T'*Q = Q'*T alone,
%      which moved the unreached coefficients above the residual of the solve);
%   3. for each back-off DELTAS(k), the bound gf = gam*(1+DELTAS(k));
%   4. a program of slacks only for R = sym(T'*Qp) >= 0 and -K(Qp,gf) >= 0
%      (the KYP operator of the executive with Q and gam fixed): each slack
%      rebuilt exactly as the solve built it (its degree specification, terms
%      and kept basis operators, on the spaces of the solve's operator), with
%      the coefficients no slack variable reaches set to zero (they were held
%      at zero by equality rows in Q and gam alone, to the residual of the
%      solve); the check fails if a zeroed value exceeds that residual (plus
%      round-off) or 1e-7 of the largest coefficient, as in post_verify.m.
%      If that fails, slacks sized from the fixed operators, one degree up,
%      margin 0.
% gf is certified when the slack program passes the gate of post_verify:
% solver exit 'certified' (|feasratio-1| <= 0.3, no numerr, no infeasibility
% flag), status optimal and eta <= 1e-7, with every zeroed value within its
% tolerance. The first DELTAS(k) that passes ends the loop. Rows RECERT.
% INPUT  PIE: 'pie_struct'; ST: settings; DELTAS: back-offs, e.g. [1e-3 1e-2];
%        LABEL: char, printed on every row.
% OUTPUT R: 'struct' with the solve, the projection and the last slack program.
% MMP, 12/02/2026.
if nargin<4,  label = '';  end
t0 = tic;
[prog,~,gam,info] = PIETOOLS_Hinf_gain_rc(PIE,st,'Q');
h = info.hist(end);
R = struct('label',label,'gam',gam,'status',info.status,'eta',h.eta,'relres',h.relres, ...
           'ndv',h.ndv,'m',h.m,'ok',false);
fprintf('RECERT %s solve: %s, gam %.8g, eta %.2g, relres %.2g, %d variables, m %d, %.1f s\n', ...
    label,R.status,gam,R.eta,R.relres,R.ndv,R.m,toc(t0));
if ~isfinite(gam) || ~isfield(info.aux,'Qm')
    fprintf('RECERT %s: no bound or no Q to fix\n',label);  return
end
aux = info.aux;     p = info.parts;
Qn = getsol_lpivar(prog,aux.Qm);
PIEc = exec_pie(PIE);   stx = exec_sop_settings(st);   tl = exec_tools(PIEc,stx);   stx.sop = tl.sop;
% 2. The equality rows of the solve in Q alone, or in Q and gam: At{e}'*x =
% b{e} (lpi_soseq), x in decvartable order; a name's equations use its first
% table row (getsol_lpivar). Rows with any other variable (a slack) are left.
t1 = tic;
dtab = prog.decvartable;    if isstring(dtab),  dtab = cellstr(dtab);   end;    dtab = dtab(:);
Zq = aux.Qm.Zd;     if isstring(Zq),  Zq = cellstr(Zq);   end;  Zq = Zq(:);
[inq,posq] = ismember(dtab,Zq);
iQ = accumarray(reshape(posq(inq),[],1),reshape(find(inq),[],1),[numel(Zq),1],@min,0);
iQ = iQ(iQ>0);
ig = [];    if ~isempty(aux.obj),  ig = find(strcmp(dtab,aux.obj.dvarname{1}),1);  end
inQg = false(numel(dtab),1);    inQg([iQ; ig(:)]) = true;
AQ = {};    Ag = {};    bq = {};
for e = reshape(find(strcmp(prog.expr.type,'eq')),1,[])
    At = prog.expr.At{e};
    L = find(any(At,1) & ~any(At(~inQg,:),1));     % equations in Q (and gam) only
    if isempty(L),  continue,  end
    AQ{end+1} = At(iQ,L)';  bq{end+1} = full(prog.expr.b{e}(L));    %#ok<AGROW>
    if isempty(ig),  Ag{end+1} = sparse(numel(L),1);  else,  Ag{end+1} = At(ig,L)';  end %#ok<AGROW>
end
AQ = vertcat(AQ{:});    Ag = vertcat(Ag{:});    bq = vertcat(bq{:});
xQ0 = prog.solinfo.RRx(iQ);
R.E0 = maxabs_opvar(p.Tm'*Qn - Qn'*p.Tm);   qm = maxabs_opvar(Qn);
fprintf('RECERT %s rows in Q (and gam) alone: %d, on %d Q variables; residual at the solve %.2g; |T''Q - Q''T| %.2g; %.1f s\n', ...
    label,numel(bq),numel(iQ),full(max(abs(AQ*xQ0 + Ag*gam - bq))),R.E0,toc(t1));
% The residuals of the solve on the rows of the two slacks: they bound the
% residue that a rebuilt slack may set to zero
RK = -getsol_lpivar(prog,aux.Km) - getsol_lpivar(prog,aux.Nm);
if isfield(aux.li,'margin') && aux.li.margin>0,  RK = RK + aux.li.margin*aux.li.eD;  end
RR = getsol_lpivar(prog,aux.Rm) - getsol_lpivar(prog,aux.NRm);
if isfield(aux.liR,'margin') && aux.liR.margin>0,  RR = RR + aux.liR.margin*aux.liR.eD;  end
rK = maxabs_opvar(RK);  rR = maxabs_opvar(RR);
% 3.-4. For each back-off: the projection of Q onto those rows at gam = gf
% (the minimum-norm correction, lsqr from 0), the slacks sought with Q and gam fixed
for d = deltas(:)'
    gf = gam*(1+d);     t1 = tic;
    [dx,flag,relp] = lsqr(AQ,bq - Ag*gf - AQ*xQ0,1e-14,20000);
    progq = prog;   progq.solinfo.RRx(iQ) = xQ0 + dx;
    Qp = getsol_lpivar(progq,aux.Qm);
    R.E1 = maxabs_opvar(p.Tm'*Qp - Qp'*p.Tm);   R.dq = maxabs_opvar(Qp - Qn);
    fprintf('RECERT %s projection at gam %.8g: rows residual %.2g, |T''Q - Q''T| %.2g, |dQ| %.2g of |Q| %.2g (lsqr flag %d, relres %.2g), %.1f s\n', ...
        label,gf,full(max(abs(AQ*(xQ0+dx) + Ag*gf - bq))),R.E1,R.dq,qm,flag,relp,toc(t1));
    Rp = 0.5*(p.Tm'*Qp + Qp'*p.Tm);     mR = maxabs_opvar(Rp);
    Kp = [-(gf*p.Iw),   p.Dzw',         p.Bw'*Qp;
           p.Dzw,       -(gf*p.Iz),     p.Cz;
           Qp'*p.Bw,    p.Cz',          p.Am'*Qp + Qp'*p.Am];
    mK = maxabs_opvar(Kp);
    tolR = min(rR + 1e-12*mR, 1e-7*mR);     tolK = min(rK + 1e-12*mK, 1e-7*mK);
    t2 = tic;
    prog3 = lpiprogram(PIEc.vars(:,1),PIEc.vars(:,2),PIEc.dom,stx);
    [prog3,liR3] = slack_like(prog3,Rp,struct('like_li',aux.liR,'ref',aux.Rm));
    [prog3,liK3] = slack_like(prog3,-Kp,struct('like_li',aux.li,'ref',aux.Km));
    [r,okg] = solve_gate(prog3,stx);
    okz = liR3.drop<=tolR && liK3.drop<=tolK;
    ok = okg && okz;
    att = sprintf('slacks of the solve rebuilt, residue R %.2g (tol %.2g), K %.2g (tol %.2g)',liR3.drop,tolR,liK3.drop,tolK);
    if ~ok && d==deltas(end)        % the costly fallback only at the largest back-off
        oR = aux.oR;    oR.cap = tl.capfor(Rp);     oR.dw = oR.dw + 1;  oR.margin = 0;
        oK = aux.oK;    oK.cap = tl.capfor(Kp);     oK.dw = oK.dw + 1;  oK.margin = 0;
        prog4 = lpiprogram(PIEc.vars(:,1),PIEc.vars(:,2),PIEc.dom,stx);
        prog4 = lpi_ineq(prog4,Rp,oR);  prog4 = lpi_ineq(prog4,-Kp,oK);
        [r4,ok4] = solve_gate(prog4,stx);
        att = sprintf('%s: %s, fr %.3g, eta %.2g; then slacks of the fixed operators one degree up, margin 0',att,r.exst,r.fr,r.eta);
        r = r4;     ok = ok4;
    end
    verdict = 'not certified';  if ok,  verdict = 'CERTIFIED';  end
    fprintf('RECERT %s fixed Q, gam %.8g (+%g): %s, solver %s, fr %.3g, eta %.2g, %d variables, m %d (%s): %s, %.1f s\n', ...
        label,gf,d,r.exst,r.status,r.fr,r.eta,r.ndec,r.m,att,verdict,toc(t2));
    R.gf = gf;  R.ok = ok;  R.exst = r.exst;  R.eta2 = r.eta;  R.fr2 = r.fr;  R.ndv2 = r.ndec;  R.m2 = r.m;
    if ok,  break,  end
end
end

% ------------------------------------------------------------------------
function [r,ok] = solve_gate(prog,stx)
% Solve the slack program; the gate of post_verify.
prog = lpisolve(prog,stx.sos_opts);
cl = lpi_classify(prog,[]);
r = solrec(prog);   r.exst = cl.status;     r.eta = cl.eta;
ok = strcmp(r.status,'certified') && strcmp(r.exst,'optimal') && r.eta <= 1e-7;
end

function [prog,li] = slack_like(prog,P,o)
% The slack of the solve on the target P (post_verify.m, 11/21/2026): the
% positive operator with the degree specification, terms and kept basis
% operators recorded in o.like_li, on the spaces of o.ref, the same margin;
% P - Pop == 0 with its residue rows zeroed (LI.drop the largest value zeroed).
li = o.like_li;   ref = P;   if isfield(o,'ref') && ~isempty(o.ref),  ref = o.ref;  end
[sp,dm] = opvar_space_list(ref,'out');
dom = struct('vars',{ref.vars},'dom',ref.dom);
popts = struct('psatz',li.terms.codes,'psatz_offset',li.terms.offsets);
if isfield(li.terms,'rows') && ~isempty(li.terms.rows)
    popts.psatz_rows = li.terms.rows;   popts.psatz_rows_offset = li.terms.rows_offsets;
end
if ~isempty(li.include) && any(~cellfun(@isempty,li.include)),  popts.include = li.include;  end
[prog,Pop] = poslpivar_direct(prog,dm,sp,dom,li.deg,popts);
if li.margin>0,  P = P + li.margin*li.eD;  end
[E,li.drop] = zero_unreached(P - Pop);
prog = lpi_eq(prog,E,'symmetric');
end

function [E,drop] = zero_unreached(E)
% The constant coefficients of the 'dopvar' E that carry no decision variable
% set to zero (post_verify.m); DROP the largest |coefficient| set to zero.
drop = 0;
for k = 1:numel(E.C)
    B = E.C{k};     [i,j] = ind2sub(size(E.C),k);
    if isa(B,'sdopvar')
        hit = false;
        for t = 1:numel(B.params.A)
            a = B.params.A{t};
            if isempty(a) || ~any(a),  continue,  end
            if isempty(B.params.B{t}),  u = a~=0;
            else,                       u = reshape(~any(B.params.B{t},1),size(a)) & a~=0;
            end
            if any(u),  drop = max(drop,full(max(abs(a(u)))));  a(u) = 0;  B.params.A{t} = a;  hit = true;  end
        end
        if hit,  E.C{i,j} = [];  E.C{i,j} = B;  end
    elseif isa(B,'sopvar')
        for t = 1:numel(B.params)
            if ~isempty(B.params{t}) && any(B.params{t}(:)),  drop = max(drop,full(max(abs(B.params{t}(:)))));  end
        end
        E.C{i,j} = [];
    end
end
end

function r = solrec(prog)
% The solver exit read as the harness reads it (lb_exec, post_verify).
r = struct('status','nosolinfo','fr',NaN,'pinf',NaN,'dinf',NaN,'numerr',NaN,'ndec',NaN,'m',NaN);
if isfield(prog,'decvartable'),  r.ndec = numel(prog.decvartable);  end
if isfield(prog,'solinfo') && isfield(prog.solinfo,'info')
    in = prog.solinfo.info;
    if isfield(in,'feasratio'),  r.fr = double(in.feasratio);  end
    for k = {'pinf','dinf','numerr'}
        if isfield(in,k{1}),  r.(k{1}) = double(in.(k{1}));  end
    end
    if isfield(prog.solinfo,'y'),  r.m = numel(prog.solinfo.y);  end
end
if any(isnan([r.fr r.pinf r.dinf r.numerr])),                    r.status = 'nosolinfo';
elseif abs(r.fr-1)<=0.3 && ~r.numerr && ~r.pinf && ~r.dinf,      r.status = 'certified';
elseif abs(r.fr-1)<=0.3 && r.numerr && ~r.pinf && ~r.dinf,       r.status = 'inaccurate';
elseif r.pinf || r.dinf || abs(r.fr+1)<=0.1,                     r.status = 'infeasible';
else,                                                            r.status = 'unknown';
end
end

function m = maxabs_opvar(D)
% M = MAXABS_OPVAR(D) the largest |coefficient| of the 'opvar' object D.
m = 0;
for k = 1:numel(D.C)
    B = D.C{k};
    if isa(B,'sopvar')
        for t = 1:numel(B.params),  if ~isempty(B.params{t}),  m = max(m,full(max(abs(B.params{t}(:)))));  end,  end
    elseif isnumeric(B) && ~isempty(B)
        m = max(m,full(max(abs(B(:)))));
    end
end
end
