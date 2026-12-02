function R = recert_fixgam(PIE,st,gam,deltas,label)
% R = RECERT_FIXGAM(PIE,ST,GAM,DELTAS,LABEL) recertifies an H-infinity gain
% bound of the direct form 'Q' by re-solving the gain LPI with the bound
% fixed slightly above the optimum GAM of the minimizing solve (12/02/2026;
% maintainer: "optimizing gains tends to amplify errors. Back off on the gain
% slightly"): for each DELTAS(k), PIETOOLS_Hinf_gain(PIE,ST,'Q',gf) with
% gf = GAM*(1+DELTAS(k)), a feasibility LPI whose solution lies inside the
% feasible set rather than on its boundary. gf is certified when the solve
% passes the gate of post_verify: solver exit 'certified' (|feasratio-1| <=
% 0.3, no numerr, no infeasibility flag), status optimal, eta <= 1e-7. The
% first DELTAS(k) that passes ends the loop. Rows RECERT.
% MMP, 12/02/2026.
R = struct('label',label,'gam',gam,'ok',false);
for d = deltas(:)'
    gf = gam*(1+d);     t0 = tic;
    [prog,~,~,info] = PIETOOLS_Hinf_gain(PIE,st,'Q',gf);
    h = info.hist(end);     r = solrec(prog);
    ok = strcmp(r.status,'certified') && strcmp(info.status,'optimal') && h.eta <= 1e-7;
    verdict = 'not certified';  if ok,  verdict = 'CERTIFIED';  end
    fprintf('RECERT %s gam fixed at %.8g (+%g), Q free: %s, solver %s, fr %.3g, eta %.2g, relres %.2g, %d variables, m %d, %d pass(es): %s, %.1f s\n', ...
        label,gf,d,info.status,r.status,r.fr,h.eta,h.relres,h.ndv,h.m,numel(info.hist),verdict,toc(t0));
    R.gf = gf;  R.ok = ok;  R.exst = info.status;   R.eta2 = h.eta;     R.fr2 = r.fr;
    if ok,  break,  end
end
end

function r = solrec(prog)
% The solver exit read as the harness reads it (lb_exec, post_verify).
r = struct('status','nosolinfo','fr',NaN,'pinf',NaN,'dinf',NaN,'numerr',NaN);
if isfield(prog,'solinfo') && isfield(prog.solinfo,'info')
    in = prog.solinfo.info;
    if isfield(in,'feasratio'),  r.fr = double(in.feasratio);  end
    for k = {'pinf','dinf','numerr'}
        if isfield(in,k{1}),  r.(k{1}) = double(in.(k{1}));  end
    end
end
if any(isnan([r.fr r.pinf r.dinf r.numerr])),                    r.status = 'nosolinfo';
elseif abs(r.fr-1)<=0.3 && ~r.numerr && ~r.pinf && ~r.dinf,      r.status = 'certified';
elseif abs(r.fr-1)<=0.3 && r.numerr && ~r.pinf && ~r.dinf,       r.status = 'inaccurate';
elseif r.pinf || r.dinf || abs(r.fr+1)<=0.1,                     r.status = 'infeasible';
else,                                                            r.status = 'unknown';
end
end
