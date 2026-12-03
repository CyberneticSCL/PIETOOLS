function pv_probe(H)
% PV_PROBE(H) checks the operator constructions of the harness families on
% the export H and prints one line per check.
% MMP, 12/02/2026.
pv_setup(H);
pvar s s_dum x y
% (a) random self-adjoint 1-D: R2(s,th) = R1(th,s)'
k1 = 1 + 2*s - s_dum + s*s_dum^2;
P = op1d(3, k1, pv_swap(k1,s,s_dum));
fprintf('(a) self-adjoint 1-D: P==P'' %d, vars %s, dom %s\n',P==P',strjoin(P.vars,','),mat2str(P.dom));
lam = pv_gal1d(P,[24 36 48]);   fprintf('    galerkin lam %s\n',mat2str(lam,12));
% (b) R^2 x L2^2, self-adjoint
A = [2 1;1 3];  Q1 = [s, 1; 0, s^2];    R0 = [1+s, s; s, 2];
R1 = [s*s_dum, 1; s_dum, 0];
opvar M;    M.P = A;    M.Q1 = Q1;  M.Q2 = Q1';  M.R.R0 = R0;   M.R.R1 = R1;   M.R.R2 = pv_swap(R1,s,s_dum)';
fprintf('(b) R^2 x L2^2: M==M'' %d, size %s\n',M==M',mat2str(size(M)));
fprintf('    galerkin lam %s\n',mat2str(pv_gal1d(M,[24 36 48]),12));
% (c) no spatial variable
opvar Z;    Z.P = [2 1;1 2];
fprintf('(c) matrix: nv %d, galerkin lam %s (eig %g)\n',numel(Z.vars),mat2str(pv_gal1d(Z,24)),min(eig([2 1;1 2])));
% (d) the full integral in 2-D and 3-D
J2 = int2opvar(1,{'x','y'},[0 1;0 1]);      I2 = eye_opvar(J2);
fprintf('(d) J2: vars %s, size %s, (I-J)==(I-J)'' %d\n',strjoin(J2.vars,','),mat2str(size(J2)),(I2-J2)==(I2-J2)');
J3 = int2opvar(1,{'s1','s2','s3'},repmat([0 1],3,1));
fprintf('    J3: vars %s, size %s\n',strjoin(J3.vars,','),mat2str(size(J3)));
% (e) R x L2[x,y]: [p, a int; a, I]
a = 0.7;
Q1 = int2opvar(a,struct('in',{{'x','y'}},'out',{{}}),struct('in',[0 1;0 1],'out',zeros(0,2)));
Q2 = int2opvar(a,struct('in',{{}},'out',{{'x','y'}}),struct('in',zeros(0,2),'out',[0 1;0 1]));
E1 = eye_opvar(1,{{}},zeros(0,2));
Pm = [2*E1, Q1; Q2, I2];
fprintf('(e) mixed 2-D: size %s, vars %s, Pm==Pm'' %d\n',mat2str(size(Pm)),strjoin(Pm.vars,','),Pm==Pm');
% (f) blkdiag of operators in x and in y
opvar Px;   Px.R.R0 = 1+x;
opvar Py;   Py.R.R0 = 2-y;
B = blkdiag(Px,Py);
fprintf('(f) blkdiag: size %s, vars %s\n',mat2str(size(B)),strjoin(B.vars,','));
% (g) DN heat: lam_max(T''T) = 16/pi^4
T = pv_heat(1,{'DN'});      TT = T'*T;
lg = pv_gal1d(-TT,[24 36]);
fprintf('(g) DN heat: -lam_min(-T''T) %s vs 16/pi^4 = %.12g\n',mat2str(-lg,12),16/pi^4);
T = pv_heat(1,{'DD'});      TT = T'*T;
fprintf('    DD heat: %s vs 1/pi^4 = %.12g\n',mat2str(-pv_gal1d(-TT,[24 36]),12),1/pi^4);
% (h) vectorized polynomial evaluation
m = 1 + x*y - 3*x^2*y;   X = rand(5,2);
v1 = pv_peval(m,{'x','y'},X);   v2 = zeros(5,1);
for i = 1:5,  v2(i) = double(subs(m,[x;y],X(i,:)'));  end
fprintf('(h) peval max error %.2e\n',max(abs(v1-v2)));
% (i) the executive, verbose off
st = lpisettings('light');  st.sop.verbose = false;
[~,info] = PIETOOLS_positivity(P,st,0);
fprintf('(i) executive on (a): %s, certified %d, refuted %d, lam %.6g\n',info.status,info.certified,info.refuted,info.lam);
fprintf('## pv_probe done %s\n',char(datetime('now')));
end

function P = op1d(r0,k1,k2)
% The 1-D operator with multiplier R0 and kernels R1, R2
opvar P;    P.R.R0 = r0;   P.R.R1 = k1;    P.R.R2 = k2;
end
