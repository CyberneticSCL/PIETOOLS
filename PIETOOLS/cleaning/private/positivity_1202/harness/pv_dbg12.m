function pv_dbg12(H)
% PV_DBG12(H) where the certificate of m = (s1-2.5)^2+(s2-4)^2-0.01 on
% [2,3]x[3,5] differs from P: the R22 cells of P, Pop and P - Pop (largest
% |coefficient| and values on a grid), and the blocks of each container.
% MMP, 12/02/2026.
pv_setup(H);
st = lpisettings('light');  st.sop.verbose = false;
pvar s1 s2 s1_dum s2_dum
m = (s1-2.5)^2 + (s2-4)^2 - 0.01;   a = [2 3;3 5];
opvar P;    P.I = a;    P.R22{1,1} = m;
[~,info] = PIETOOLS_positivity(P,st,0);
Q = info.Pop;   E = P - Q;
fprintf('certified %d, res %.3g; blocks: P %s, Pop %s, E %s\n',info.certified,info.res, ...
    mat2str(size(P.C)),mat2str(size(Q.C)),mat2str(size(E.C)));
fprintf('Pop vars %s dom %s; E vars %s dom %s\n',strjoin(Q.vars,','),mat2str(Q.dom),strjoin(E.vars,','),mat2str(E.dom));
nm = {'s1','s2','s1_dum','s2_dum'};
[X,Y] = meshgrid(linspace(2,3,21),linspace(3,5,21));
pts = [X(:),Y(:),X(:),Y(:)];
for Z = {P, Q, E}
    K = pie2piesim(piess(Z{1},Z{1}));   R = K.T.R22;
    fprintf('  R22 cells (%s):',class(R));
    for i = 1:3
        for j = 1:3
            c = polynomial(R{i,j});
            if isempty(c.coefficient),  v = 0;  else,   v = max(abs(full(c.coefficient(:))));  end
            fprintf(' {%d,%d} %.2g',i,j,v);
        end
    end
    c11 = polynomial(R{1,1});
    if ~isempty(c11.varname),   vv = pv_peval(c11,nm,pts);  fprintf(' | {1,1} on grid [%.4g, %.4g]',min(vv),max(vv));    end
    fprintf('\n');
end
end
