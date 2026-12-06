function ds_proto_test(H)
% DS_PROTO_TEST(H) the prototype DS_STABILITY_UNIT on 1-D Dirichlet heat
% equations off the unit interval, against the stock executive on the same
% PIE: certification, eta, and, on the Legendre subspace of degree 24 of
% the domain of the PIE, the least Rayleigh quotient of the returned P and
% the largest of T'PA + A'PT, against those of Pu and of its derivative
% operator on the unit box (equal in exact arithmetic, U unitary).
% MMP, 12/03/2026.
ds_setup(H);
cs = {[2 3],1.5; [2 3],0.9; [10 11],1.1; [10 11],0.9; [0 10],0.9; [5 10],0.5};
for i = 1:size(cs,1)
    dom = cs{i,1};  L = diff(dom);  lam = cs{i,2}*pi^2/L^2;
    PIE = ds_sys('D',dom,lam,'a');
    [~,~,i0] = PIETOOLS_stability(PIE,[],'P');
    t0 = tic;   [~,P,info] = ds_stability_unit(PIE,[],'P');     t = toc(t0);
    l = NaN(1,4);
    if ~isempty(P)
        Pu = info.unitbox.Pu;   PIEu = ds_unitpie(PIE);
        Dm = PIE.T'*P*PIE.A + PIE.A'*P*PIE.T;
        Du = PIEu.T'*Pu*PIEu.A + PIEu.A'*Pu*PIEu.T;
        l = [gal(P), gal(Pu), -gal(-Dm), -gal(-Du)];
    end
    fprintf(['  [%g,%g] lam/lam* %.2f: stock %s cert %d eta %.1e | prototype %s cert %d eta %.1e, %.1f s | ' ...
             'lmin P %.6e (unit %.6e), lmax D %.3e (unit %.3e)\n'], ...
            dom,cs{i,2},i0.status,i0.certified,i0.hist(end).eta,info.status,info.certified,info.hist(end).eta,t,l);
end
fprintf('## ds_proto_test done %s, peak %.2f GB\n',char(datetime('now')),ds_peak());
end

function lam = gal(P)
% least Rayleigh quotient of (P+P')/2 on the Legendre subspace of degree 24
Ps = 0.5*(P + P');
S = pie2piesim(piess(Ps,Ps));
M = pie_disc(S.T,24);   M = (M + M')/2;     lam = min(eig(M));
end
