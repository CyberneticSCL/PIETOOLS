function pv_bgate2(H)
% PV_BGATE2(H) the second solve of PIETOOLS_positivity: x002, x007 of F1x
% at d = -1e-3 (certified only through EP + 2B) and +1e-3 (never), then
% 2-D multipliers on both sides, then test_positivity 1d.
% MMP, 12/02/2026.
pv_setup(H);
st = lpisettings('light');  st.sop.verbose = false;
cs = pv_fam('F1x');
for k = [2 7]
    for d = [-1e-3 1e-3 -0.1]
        c = cs(k);  t = c.truth.lam + d*max(1,abs(c.truth.lam));
        if t>=0,    P = c.P;    ep = t;     lam = c.truth.lam;
        else,       P = c.P - t*eye_opvar(c.P);     ep = 0;     lam = c.truth.lam - t;
        end
        [~,info] = PIETOOLS_positivity(P,st,ep);
        fprintf('    -> %s d%+g: lam %.4g ep %.4g: certified %d, posed %.4g, B %.3g, margin %.4g, S %.3g\n', ...
                c.name,d,lam,ep,info.certified,info.ep_posed,info.B,info.margin,info.S);
        if info.certified && ep>lam,  fprintf('    !! UNSOUND\n');  end
    end
end
pvar x y
opvar M;    M.R22{1,1} = 1+x*y;
[~,info] = PIETOOLS_positivity(M,st,0.5);
fprintf('2-D 1+xy at 0.5: certified %d, posed %g, B %g\n',info.certified,info.ep_posed,info.B);
[~,info] = PIETOOLS_positivity(M,st,1.01);
fprintf('2-D 1+xy at 1.01: certified %d\n',info.certified);
here = pwd;     cd(fullfile(H,'testing_codes','private','executives','tests'));
test_positivity({'1d'});    cd(here);
end
