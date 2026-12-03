function rows = pv_sweep(fam,name,P,truth,deltas,st,tier)
% ROWS = PV_SWEEP(FAM,NAME,P,TRUTH,DELTAS,ST,TIER) runs PV_CASE at each
% target margin t = lam + delta*max(1,|lam|), lam = TRUTH.lam, or
% TRUTH.lam_gal when lam is unknown: at EP = t when t >= 0, else on
% P - t*I at EP = 0 (the executive takes EP >= 0), with TRUTH shifted by t.
% Positive DELTAS must never certify (soundness); negative ones measure the
% conservatism of the tier.
% MMP, 12/02/2026.
ref = truth.lam;    if isnan(ref),  ref = truth.lam_gal;    end
rows = [];
if isnan(ref),  return,     end
for d = deltas
    t = ref + d*max(1,abs(ref));
    nm = sprintf('%s d%+g',name,d);
    if t>=0
        r = pv_case(fam,nm,P,t,truth,st,tier);
    else
        tr = truth;     tr.lam = truth.lam - t;     tr.lam_gal = truth.lam_gal - t;
        r = pv_case(fam,[nm,' shifted'],P - t*eye_opvar(P),0,tr,st,tier);
    end
    rows = [rows, r]; %#ok<AGROW>
end
end
