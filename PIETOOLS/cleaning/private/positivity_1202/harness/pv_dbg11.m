function pv_dbg11(H)
% PV_DBG11(H) reads back the multiplier written by the 2025 2-D field
% syntax: P.I = box, P.R22{1,1} = m; compares the field read, the kernel
% of pie2piesim and m on a grid, on [2,3]x[3,5] and on [0,1]^2.
% MMP, 12/02/2026.
pv_setup(H);
pvar s1 s2
m = (s1-2.5)^2 + (s2-4)^2 - 0.01;
for box = {[2 3;3 5],[0 1;0 1]}
    a = box{1};
    opvar P;
    if ~isequal(a,[0 1;0 1]),   P.I = a;    end
    P.R22{1,1} = m;
    [X,Y] = meshgrid(linspace(a(1,1),a(1,2),101),linspace(a(2,1),a(2,2),101));
    pts = [X(:),Y(:)];
    vm = pv_peval(m,{'s1','s2'},pts);
    r = P.R22;  if iscell(r),   r = r{1,1};     end
    vr = pv_peval(polynomial(r),{'s1','s2'},pts);
    K = pie2piesim(piess(P,P));     K = K.T.R22;    if iscell(K),   K = K{1,1};     end
    vk = pv_peval(polynomial(K),{'s1','s2'},pts);
    fprintf('box %s: dom %s | m [%.4g, %.4g] | field read [%.4g, %.4g] max|diff| %.3g | pie2piesim [%.4g, %.4g] max|diff| %.3g\n', ...
        mat2str(a),mat2str(P.dom),min(vm),max(vm),min(vr),max(vr),max(abs(vr-vm)),min(vk),max(vk),max(abs(vk-vm)));
    fprintf('   field read: %s\n',char(polynomial(r)));
    B = P.C{1,1};   fprintf('   block class %s, vars.out %s\n',class(B),strjoin(B.vars.out,','));
end
end
