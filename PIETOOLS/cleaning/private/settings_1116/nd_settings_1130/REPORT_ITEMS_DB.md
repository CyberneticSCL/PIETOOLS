# Items for DB (Dan Braghini), 12/01/2026, from the 3-D settings run (MMP session)

## PIETOOLS_Hinf_OFcontrol: the storage-equality construction

executives/PIETOOLS_Hinf_OFcontrol.m (DB, 10/31/2026) declares R and V from the storage row,
Q at the degrees of R and U at the degrees of V (`dQ = get_lpivar_degs(Rm); dU = get_lpivar_degs(Vm)`,
line 226), and imposes the equalities T'*Q = R and T'*T*U = V (lines 237-238).

The same construction in PIETOOLS_Hinf_gain form 'Q' (R from the storage row, Q at its degrees,
T'*Q = R) leaves no feasible R when the storage row is structured, which it is in two or more
variables: measured UNKNOWN on the four 2-D gain rows of the library (PDE 45, 46, 47, 71; Sister
session, 11/18/2026), on the 2-D twin of the damped wave in every setting and both formulations
(12/01), and on the 3-D damped wave (m 58,776). The stability executive hit the same failure (S3,
2-D) until 11/17 and the gain executive was changed on 12/01 (maintainer: "This is a failure of the
code and needs to be fixed"): Q is posed directly with the shape of T at sop.deg_Q, T'*Q = Q'*T,
R = (T'*Q + Q'*T)/2 >= 0 by a slack sized from its own support, the KYP slack likewise, base
raise 0 (header entry MMP, 12/01/2026 in PIETOOLS_Hinf_gain.m; the 11/18 diagnosis in
cleaning/private/settings_1116/gainform_directQ_1118.md).

Expected in PIETOOLS_Hinf_OFcontrol: the same failure in two or more variables for any plant whose
certificate is not in the storage row's class (waves, plates; possibly others). Not measured on
OFcontrol tonight (your executive; reported, not patched). The direct construction would pose Q
with the shape of T and U with the shape of T'*T (or of T), tie each by its self-adjointness
equality, define R := sym(T'*Q) and V := sym(T'*T*U), and size the coupling slack
[R T'T; T'T V] >= 0 and the LPI slack from their own supports.
