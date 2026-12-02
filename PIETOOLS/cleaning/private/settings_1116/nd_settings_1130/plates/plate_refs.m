% plate_refs: path check and the modal references of the hinged damped
% Kirchhoff plate x_tt + 2 a x_t + Lap^2 x = f on [0,1]^2, hinged edges
% (x = 0, x_{s_j s_j} = 0): modes sin(k1 pi s1) sin(k2 pi s2),
% lam_k = (pi^2 (k1^2 + k2^2))^2.  20 odd modes per direction.
% (a) distributed f = w(t,s) in L2, z = int x: induced norm
%     max_om sqrt(sum_k phat_k^2 / |lam_k - om^2 + 2 a i om|^2),
%     phat_k^2 = prod_j 8/(kj^2 pi^2) (odd kj);
% (b) f = b(s) w(t), b = s1(1-s1) s2(1-s2), z1 = int x (scalar transfer
%     function): max_om |sum_k phat_k bhat_k / (lam_k - om^2 + 2 a i om)|,
%     bhat_k = prod_j 2^{1/2} 4/(kj^3 pi^3) ... computed from the normalized mode.
cd('C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS'); pietools_path_update;
disp(which('opvar','-all')); disp(which('lpiscript','-all')); disp(which('convert','-all'));
disp(which('PIETOOLS_Hinf_gain','-all')); disp(which('libcheck','-all'));
ks = 1:2:39;                                   % odd modes, 20 per direction
[K1,K2] = ndgrid(ks,ks);
lam = (pi^2*(K1.^2+K2.^2)).^2;
% normalized mode phi_k = 2 sin(k1 pi s1) sin(k2 pi s2): int phi_k = 2*(2/(k1 pi))*(2/(k2 pi))
phat = 2*(2./(K1*pi)).*(2./(K2*pi));           % phat^2 = prod 8/(kj^2 pi^2)
% int_0^1 s(1-s) sin(k pi s) ds = 4/(k pi)^3 for odd k
bhat = 2*(4./(K1*pi).^3).*(4./(K2*pi).^3);
om = [0, logspace(-1,4,200001)];
for a = [0.5 1 2 5 10 20]
    g = zeros(size(om));  h = zeros(size(om));
    for i = 1:numel(om)
        d = lam - om(i)^2 + 2i*a*om(i);
        g(i) = sqrt(sum(phat(:).^2./abs(d(:)).^2));
        h(i) = abs(sum(phat(:).*bhat(:)./d(:)));
    end
    [gm,ig] = max(g);  [hm,ih] = max(h);
    % refine around the peaks
    for rep = 1:2
        omf = linspace(om(max(ig-1,1)),om(min(ig+1,end)),20001);
        gf = arrayfun(@(o) sqrt(sum(phat(:).^2./abs(lam(:)-o^2+2i*a*o).^2)),omf);
        [gm,j] = max(gf);  omg = omf(j);
        omf2 = linspace(om(max(ih-1,1)),om(min(ih+1,end)),20001);
        hf = arrayfun(@(o) abs(sum(phat(:).*bhat(:)./(lam(:)-o^2+2i*a*o))),omf2);
        [hm,j2] = max(hf);  omh = omf2(j2);
    end
    fprintf('a = %g: L2-dist Hinf = %.6g at om = %.5g (static %.6g); weighted w(t): Hinf = %.6g at om = %.5g (static %.6g)\n', ...
        a, gm, omg, g(1), hm, omh, h(1));
end
fprintf('lam_1 = %.6g, om_1 = %.6g, zeta(a=1) = %.4g\n', lam(1,1), sqrt(lam(1,1)), 1/sqrt(lam(1,1)));
