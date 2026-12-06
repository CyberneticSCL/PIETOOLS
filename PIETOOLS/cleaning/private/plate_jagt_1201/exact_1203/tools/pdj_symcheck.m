function pdj_symcheck(label,tree)
% PDJ_SYMCHECK(LABEL,TREE): a posteriori check that T'Q is self-adjoint at
% the solution pdj_run saved (logs/<LABEL>_info.mat: Qsol, Tsol), on the
% export TREE (default 'master'). The executive takes V(v) = <v,T'Q v> and
% dV/dt = <v,(A'Q+Q'A)v>; the second identity uses T'Q = Q'T. The
% equality path imposes T'Q = R with R self-adjoint; the 'lpi_ineq' path
% (lpi_ineq_2d_alt: lpi_eq_2d(...,'symmetric')) imposes only the kernels
% {1,1},{2,1},{1,2},{2,2},{3,2} of T'Q = R. Reports, per R22 cell of
% E = T'Q - (T'Q)*, the largest coefficient and the largest value on 200
% random points of [0,1]^4, each relative to the same quantity of T'Q.
% MMP, 12/03/2026.
if nargin<2,  tree = 'master';  end
here = fileparts(fileparts(mfilename('fullpath')));
pdj_path(false,tree);
S = load(fullfile(here,'logs',[label '_info.mat']));
TQ = S.Tsol'*S.Qsol;
E = TQ - TQ';
vv = [TQ.var1;TQ.var2];
rng(1);  P = rand(numel(vv),200);
fprintf('SYMCHECK %s: cell | max|coef E| / max|coef T''Q| | max|E(pts)| / max|T''Q(pts)|\n',label);
worst = 0;
for i = 1:3,  for j = 1:3
    [cE,vE] = mag(E.R22{i,j},vv,P);   [cT,vT] = mag(TQ.R22{i,j},vv,P);
    fprintf('  {%d,%d}  %.3e / %.3e = %.3e   %.3e / %.3e = %.3e\n',i,j,cE,cT,cE/max(cT,eps),vE,vT,vE/max(vT,eps));
    worst = max(worst,vE/max(vT,eps));
end,  end
fprintf('SYMCHECK %s: largest relative asymmetry on the points %.3e\n',label,worst);
% Control: T'T is self-adjoint, so the same measure must vanish for it.
TT = S.Tsol'*S.Tsol;    E0 = TT - TT';    w0 = 0;
for i = 1:3,  for j = 1:3
    [~,vE] = mag(E0.R22{i,j},vv,P);   [~,vT] = mag(TT.R22{i,j},vv,P);   w0 = max(w0,vE/max(vT,eps));
end,  end
fprintf('SYMCHECK %s: control T''T, largest relative asymmetry on the points %.3e\n',label,w0);
end

function [c,v] = mag(p,vv,P)
% Largest coefficient and largest absolute value on the points P.
c = 0;  v = 0;
if isempty(p),  return,  end
if isa(p,'polynomial')
    c = full(max(abs(p.coefficient(:))));
    for k = 1:size(P,2)
        v = max(v,max(abs(reshape(double(subs(p,vv,P(:,k))),[],1))));
    end
else
    c = max(abs(p(:)));     v = c;
end
end
