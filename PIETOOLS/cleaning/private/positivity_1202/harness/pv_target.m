function r = pv_target(fam,name,P,truth,t,st,tier)
% R = PV_TARGET(FAM,NAME,P,TRUTH,T,ST,TIER) runs PV_CASE for the target
% margin T: at EP = T when T >= 0, else on P - T*I at EP = 0 (the
% executive takes EP >= 0), with TRUTH shifted by T.
% MMP, 12/02/2026.
if t>=0
    r = pv_case(fam,name,P,t,truth,st,tier);
else
    tr = truth;     tr.lam = truth.lam - t;     tr.lam_gal = truth.lam_gal - t;
    r = pv_case(fam,[name,' shifted'],P - t*eye_opvar(P),0,tr,st,tier);
end
end
