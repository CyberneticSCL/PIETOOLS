function pv_dbg15(H)
% Debug: the six F1x cases certified at d = +1e-5 with the rescaled
% executive: B, S, margin, the Gram eigenvalues of the solved program and
% the exact minimum of the certificate Pop on the domain. MMP, 12/02/2026.
pv_setup(H);
cs = pv_fam('F1x');     names = {'x005','x052','x066','x098','x129','x172'};
st = lpisettings('light');  st.sop.verbose = false;
for k = 1:numel(cs)
    if ~any(startsWith(cs(k).name,names)),  continue,   end
    c = cs(k);  lam = c.truth.lam;  t = lam + 1e-5*max(1,abs(lam));
    P = c.P;    if t<0,     P = P - t*eye_opvar(P);     lam = lam - t;  t = 0;  end
    [prog,info] = PIETOOLS_positivity(P,st,t);
    % Exact minimum of P - (margin) and of the certificate multiplier on the domain
    a = P.dom;  s = linspace(a(1),a(2),200001)';
    mP = pev1(P,s);     mPop = NaN;
    if ~isempty(info.Pop),  mPop = min(pev1(info.Pop,s));  end
    % Gram matrices of the solution: least eigenvalue of each psd block
    le = NaN;   if k==1 || startsWith(c.name,"x005"),   disp(fieldnames(prog)'); disp(fieldnames(prog.solinfo)');  end
    fprintf('%s: lam %.10g EP %.10g cert %d | B %.3g S %.3g margin %.10g tol %.3g | min P %.10g min Pop %.3g | min eig Q %.3g\n', ...
        c.name,lam,t,info.certified,info.B,info.S,info.margin,1e-6*max(1,info.S),min(mP),mPop,le);
end
end

function v = pev1(P,s)
% the multiplier R0 of a 1-D 'opvar' object at the points s
K = pie2piesim(piess(P,P));     R0 = polynomial(K.T.R.R0);
if isempty(R0.degmat),  v = full(R0.coefficient)*ones(size(s));  return,  end
v = (s.^full(R0.degmat'))*full(R0.coefficient);
end
