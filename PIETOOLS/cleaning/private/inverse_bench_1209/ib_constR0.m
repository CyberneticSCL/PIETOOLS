function ib_constR0(name,outdir)
% IB_CONSTR0(NAME,OUTDIR) the constant-R0 test of the inverse methods: the P
% of case NAME (1-D, from IB_SYNTH) with the multiplier R0(s) of every L2
% diagonal block replaced by the constant c*I, c = max_s lambda_max(R0(s)),
% so Pc = P + (c*I - R0) >= P > 0 is still self-adjoint and coercive, with
% the same kernels R1, R2 (polynomial, hence separable). The gain of Z (the
% synthesized Z) is then recovered from Pc by 'inv' and 'qp' variants, and
% one row per configuration is appended to OUTDIR/constR0.csv:
%   case, kind, config, ok, t, relres, degG, nnzG, invd, invrelrms, note.
% The closed loop is not checked: Pc is not the Lyapunov operator of the
% synthesis.
%
% DB, 12/09/2026: Initial coding.

S = load(fullfile(outdir,['syn_' name '.mat']));  R = S.R;
kind = R.case.kind;   P = R.P;   Z = R.Z;
csv = fullfile(outdir,'constR0.csv');
if ~exist(csv,'file')
    fid = fopen(csv,'w');
    fprintf(fid,'case,kind,config,ok,t,relres,degG,nnzG,invd,invrelrms,cR0,note\n');
    fclose(fid);
end
% ---- Pc: the constant multiplier on each L2 diagonal block
C = P.C;   cR0 = [];
for i = 1:size(C,1)
    b = C{i,i};
    if isempty(b) || isempty(b.vars.out),  continue,  end
    m = b.dims(1);   ZL = b.ZL{1}(:);   ZR = b.ZR{1}(:);   nL = numel(ZL);   nR = numel(ZR);
    r0 = find(ZL==0,1);   j0 = find(ZR==0,1);
    C0 = full(b.params{1});
    sg = linspace(b.dom.out(1),b.dom.out(2),401);   lmax = -Inf;
    for s = sg
        R0s = zeros(m);
        for p = 1:m,  for q = 1:m
            R0s(p,q) = (s.^ZL)'*C0((p-1)*nL+(1:nL),(q-1)*nR+j0);
        end,  end
        lmax = max(lmax,max(eig((R0s+R0s')/2)));
    end
    C0n = zeros(size(C0));
    for p = 1:m,  C0n((p-1)*nL+r0,(p-1)*nR+j0) = lmax;  end
    prm = b.params;   prm{1} = sparse(C0n);
    C{i,i} = sopvar(prm,b.vars,b.ZL,b.ZR,b.dom,b.dims);
    cR0(end+1) = lmax; %#ok<AGROW>
end
Pc = opvar(C);
if strcmp(kind,'ctrl'),  f = @(o) getController(Pc,Z,o);   else,  f = @(o) getObserver(Pc,Z,o);   end
adj = @(E) E;   if strcmp(kind,'ctrl'),  adj = @(E) E';  end
nZ = ib_colnorm(adj(Z));

cfg = {'inv_ref',struct('method','inv','N',201,'tol',1e-10,'degmax',20);
       'inv',    struct('method','inv');
       'inv_d4', struct('method','inv','deg',4);
       'inv_d8', struct('method','inv','deg',8);
       'qp_auto',struct('method','qp');
       'qp_leg10_cont', struct('method','qp','qp_deg',10);
       'qp_leg10_apply',struct('method','qp','qp_deg',10,'qp_assembly','apply')};
for c = 1:size(cfg,1)
    cn = cfg{c,1};   o = cfg{c,2};
    ok = 0; t = NaN; rr = NaN; dg = NaN; nn = NaN; d = NaN; rms = NaN; note = '';
    try
        lastwarn('');
        t0 = tic;   [G,~,gi] = f(o);   t = toc(t0);   ok = 1;
        [~,wid] = lastwarn();   if strcmp(wid,'qp_opvar:tol'),  note = 'warn qp_opvar:tol';  end
        if isfield(gi,'d'),  d = gi.d;  end
        if isfield(gi,'relrms'),  rms = max(gi.relrms);  end
        if isfield(gi,'qp'),  note = [note ' degs ' strjoin(cellfun(@(q) num2str(q.deg),gi.qp,'uni',0),'/')];  end
        if strcmp(kind,'ctrl'),  E = G*Pc - Z;  else,  E = Pc*G - Z;  end
        rr = ib_colnorm(adj(E))/nZ;
        [dg,nn] = ib_deg(G);
    catch ME
        note = [note ' ' regexprep(ME.message,'[\n,]',' ')];
    end
    fid = fopen(csv,'a');
    fprintf(fid,'%s,%s,%s,%d,%.4g,%.4e,%g,%g,%g,%.3e,%s,%s\n',name,kind,cn,ok,t,rr,dg,nn,d,rms,num2str(cR0,'%.4g/'),note);
    fclose(fid);
    fprintf('IB_CONSTR0 %s %-15s ok %d t %7.2f relres %.3e deg %g invd %g rms %.2e %s\n',name,cn,ok,t,rr,dg,d,rms,note);
end
end
