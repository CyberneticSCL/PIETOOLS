function ue_ofdiag(H)
% UE_OFDIAG(H) why the closed loops of the output-feedback controller of
% PIETOOLS_Hinf_OFcontrol exceed its bound off [0,1] (UE_SYN2): on plant C
% at a = 0 (no map), the controller Kc0 and the bound of the closed loop
% (PIETOOLS_Hinf_gain 'Q') for
%   (1) Kc0 itself;
%   (2) Kc0 mapped to [2,3] and back (RESCALE_DOM both ways), with the
%       largest relative change of a coefficient of each operator;
%   (3) Kc0 with every coefficient multiplied by 1 + 1e-12 r, r standard
%       normal (three draws);
%   (4) Kc0 with only TK perturbed so, and with only AK, BK, CK perturbed.
% A closed loop that changes under (3) as under (2) is sensitive to
% rounding, not mapped wrongly. MMP, 12/03/2026.
ds_setup(H);
rng(1203);
stOF = lpisettings('light');    stOF.eppos = 1e-7;  stOF.eppos2 = 1e-7;
PIE = plantC(0);
[~,Kc,gam,info] = PIETOOLS_Hinf_OFcontrol(PIE,stOF);
fprintf('## OF on [0,1]: %s, gam %.8g\n',info.status,gam);
f5 = {'TK','AK','BK','CK','DK'};
Kc0 = rmfield(Kc,'G');
fprintf('  (1) Kc0: closed loop %.8g\n',cl(PIE,Kc0));
fprintf('  (1) Kc0 again: closed loop %.8g\n',cl(PIE,Kc0));
% (2) the round trip through [2,3]
Kr = Kc0;   ch = zeros(1,5);
for k = 1:5
    X = Kc0.(f5{k});
    if isa(X,'opvar') && ~isempty(X.vars)
        nv = numel(X.vars);
        Y = ds_pos('rescale_dom',X,repmat([2 3],nv,1));
        Kr.(f5{k}) = ds_pos('rescale_dom',Y,repmat([0 1],nv,1));
        ch(k) = relchange(X,Kr.(f5{k}));
    end
end
fprintf('  (2) round trip through [2,3]: closed loop %.8g; largest relative coefficient change TK %.1e AK %.1e BK %.1e CK %.1e DK %.1e\n', ...
        cl(PIE,Kr),ch);
% (3) random relative perturbations 1e-12
for d = 1:3
    Kp = Kc0;
    for k = 1:5,    Kp.(f5{k}) = perturb(Kc0.(f5{k}),1e-12);  end
    fprintf('  (3) draw %d, all operators x (1 + 1e-12 r): closed loop %.8g\n',d,cl(PIE,Kp));
end
% (4) which operator carries the sensitivity
Kp = Kc0;   Kp.TK = perturb(Kc0.TK,1e-12);
fprintf('  (4) TK only: closed loop %.8g\n',cl(PIE,Kp));
Kp = Kc0;   for k = 2:4,    Kp.(f5{k}) = perturb(Kc0.(f5{k}),1e-12);  end
fprintf('  (4) AK, BK, CK only: closed loop %.8g\n',cl(PIE,Kp));
fprintf('## ue_ofdiag done %s, peak %.2f GB\n',char(datetime('now')),ds_peak());
end

function g = cl(PIE,Kc)
% the bound of PIETOOLS_Hinf_gain 'Q' on the closed loop
[~,~,g] = PIETOOLS_Hinf_gain(closedLoopPIE(PIE,Kc,'dynamic'),[],'Q');
end

function X = perturb(X,e)
% every parameter coefficient times (1 + e r), r standard normal
if ~isa(X,'opvar'),     return,     end
C = X.C;
for k = 1:numel(C)
    B = C{k};
    if ~isa(B,'sopvar'),    continue,   end
    prm = B.params;
    for t = 1:numel(prm)
        if ~isempty(prm{t}) && nnz(prm{t})>0
            [i,j,v] = find(prm{t});
            prm{t} = sparse(i,j,v.*(1 + e*randn(size(v))),size(prm{t},1),size(prm{t},2));
        end
    end
    C{k} = sopvar(prm,B.vars,B.ZL,B.ZR,B.dom,B.dims);
end
X = opvar(C,metadata(X));
end

function r = relchange(X,Y)
% the largest |coefficient| of X - Y over the largest |coefficient| of X
r = ds_pos('coef_max',X - Y)/max(ds_pos('coef_max',X),realmin);
end

function PIE = plantC(a)
% plant C of UE_SYN2 on [a, a+1]
pvar t s
d = [a a+1];
x = pde_var('state',1,s,d);     w = pde_var('in',1);    y = pde_var('sense',1);
u = pde_var('control',1);       z = pde_var('out',2);   b = (s-a)*(1-(s-a));
PDE = [diff(x,t)==diff(x,s,2)+10*x+b*u+b*w;
       z==[int(x,s,d); u];
       y==subs(diff(x,s),s,d(2));
       subs(x,s,d(1))==0; subs(x,s,d(2))==0];
evalc('PIE = convert(PDE,''pie'');');
end
