function lam = pv_gal1d(P,Ns)
% LAM = PV_GAL1D(P,NS) the least Rayleigh quotient of (P+P')/2 on the
% orthonormal Legendre subspace of degree N, for each N in NS: the least
% eigenvalue of the symmetric part of the Galerkin matrix of PIE_DISC, an
% upper bound on the least spectral value, nonincreasing in N (nested
% subspaces). P in at most one spatial variable.
% MMP, 12/02/2026.
Ps = 0.5*(P + P');
S = pie2piesim(piess(Ps,Ps));
lam = zeros(size(Ns));
for k = 1:numel(Ns)
    M = pie_disc(S.T,Ns(k));    M = (M + M')/2;     lam(k) = min(eig(M));
end
end
