function k2 = pv_swap(k,s,sd)
% K2 = PV_SWAP(K,S,SD) the polynomial (matrix) K with the variables S and
% SD exchanged, K2(s,th) = K(th,s): the kernel R2 of a self-adjoint 1-D
% operator with R1 = K is PV_SWAP(K,s,s_dum)'.
% MMP, 12/02/2026.
pvar zz_tmp
k2 = subs(subs(subs(polynomial(k),s,zz_tmp),sd,s),zz_tmp,sd);
end
