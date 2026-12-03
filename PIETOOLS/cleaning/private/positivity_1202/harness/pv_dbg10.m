function pv_dbg10(H)
% PV_DBG10(H) diagnoses the 2-D certificates on the box [2,3] x [3,5]
% (family G9): domains of P and of the program, and the multipliers of P
% and of the solved Pop on a grid over the box. MMP, 12/02/2026.
pv_setup(H);
st = lpisettings('light');  st.sop.verbose = false;
pvar s1 s2
a = [2 3;3 5];
[X,Y] = meshgrid(linspace(a(1,1),a(1,2),201),linspace(a(2,1),a(2,2),201));
ms = {(s1-2.5)^2+(s2-4)^2-0.01, 1-s1, s1-2.5};
nm = {'(s1-2.5)^2+(s2-4)^2-0.01 (min -0.01)','1-s1 (min -2)','s1-2.5 (min -0.5)'};
for k = 1:numel(ms)
    opvar P;    P.I = a;    P.R22{1,1} = ms{k};
    fprintf('\n%s: P.vars %s, P.dom %s\n',nm{k},strjoin(P.vars,','),mat2str(P.dom));
    [prog,info] = PIETOOLS_positivity(P,st,0);
    fprintf('  status %s, certified %d, res %.2g; prog.dom %s\n',info.status,info.certified,info.res,mat2str(prog.dom));
    v = pv_peval(ms{k},{'s1','s2'},[X(:),Y(:)]);
    fprintf('  min of m on the box (grid): %.6g\n',min(v));
    if info.certified
        Kp = pie2piesim(piess(info.Pop,info.Pop));    Kp = Kp.T;
        f = fieldnames(Kp);     fprintf('  Pop fields: %s\n',strjoin(f',' '));
        R = Kp.R22;     if iscell(R),   R = R{1,1};     end
        vp = pv_peval(polynomial(R),{'s1','s2'},[X(:),Y(:)]);
        fprintf('  multiplier of Pop on the box: min %.6g, max %.6g\n',min(vp),max(vp));
        [~,i] = min(vp);    fprintf('  argmin (%.3g, %.3g)\n',X(i),Y(i));
    end
end
end
