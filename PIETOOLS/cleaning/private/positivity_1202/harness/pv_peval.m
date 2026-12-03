function v = pv_peval(m,names,X)
% V = PV_PEVAL(M,NAMES,X) the scalar polynomial M at the rows of X, column
% j of X the value of the variable NAMES{j}: V(i) = M(X(i,:)), from the
% coefficients and the degree matrix of M (one pass per term).
% MMP, 12/02/2026.
m = polynomial(m);
[tf,loc] = ismember(m.varname,names);
if ~all(tf),    error('pv_peval:var','A variable of M is not in NAMES.');  end
D = full(m.degmat);     c = full(m.coefficient);
Xm = X(:,loc);
v = zeros(size(X,1),1);
for t = 1:size(D,1)
    v = v + c(t,1)*prod(Xm.^D(t,:),2);
end
end
