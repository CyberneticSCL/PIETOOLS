% plate_check: converter check of the plate PIEs on polynomial modes.
% Hinged: x1 = f(s1) f(s2), f = s - 2 s^3 + s^4 (f = f'' = 0 at 0, 1),
% x_f1 = f''''(s1) f''''(s2) = 576; T x_f = x1 and A x_f = [x2; -Lap^2 x1 - 2a x2 + ...]
% with x2 = 0. Clamped: g = s^2 - 2 s^3 + s^4 (g = g' = 0 at 0, 1), x_f = 576.
cd('C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS'); pietools_path_update;
addpath('C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130/plates');
pvar s1 s2
s = [s1;s2];  dom = [0,1;0,1];  a = 1;
% ---- hinged, x2 in L2
clear stateNameGenerator
x1 = pde_var(s,dom,[4;4]);  x2 = pde_var(s,dom);  w = pde_var('in',1,s,dom);  z = pde_var('out',1);
lap2 = diff(x1,s1,4) + 2*diff(x1,[s1;s2],[2;2]) + diff(x1,s2,4);
PDE = [diff(x1,'t')==x2;  diff(x2,'t')==-lap2 - 2*a*x2 + w;  z==int(x1,s,dom);
       subs(x1,s1,0)==0;   subs(diff(x1,s1,2),s1,0)==0;   subs(x1,s1,1)==0;   subs(diff(x1,s1,2),s1,1)==0;
       subs(x1,s2,0)==0;   subs(diff(x1,s2,2),s2,0)==0;   subs(x1,s2,1)==0;   subs(diff(x1,s2,2),s2,1)==0];
PIE = convert_PIETOOLS_PDE(PDE);
f = @(v) v - 2*v^3 + v^4;   fpp = @(v) 12*v^2 - 12*v;
X1 = f(s1)*f(s2);   Xf = [polynomial(576); polynomial(0)];
Tx = applyc(PIE.T,Xf);   Ax = applyc(PIE.A,Xf);
lap2X1 = 24*f(s2) + 2*fpp(s1)*fpp(s2) + 24*f(s1);
e1 = cmax(Tx(1)-X1);  e2 = cmax(Tx(2));  e3 = cmax(Ax(1));  e4 = cmax(Ax(2)+lap2X1);
fprintf('hinged (x2 in L2): |T xf - x1| %.2e, |T xf(2)| %.2e, |A xf(1)| %.2e, |A xf(2) + Lap^2 x1| %.2e\n',e1,e2,e3,e4);
% z = int x1: C1 xf should be int f(s1) f(s2) = (1/2 - 1/2 + 1/5)^2 = (1/5)^2 = 0.04
Cz = applyc(PIE.C1,Xf);   fprintf('hinged: C1 xf = %s (int x1 = 0.04)\n',num2str(double(Cz)));
% the velocity block: xf = [0; h] with x2 = h(s1,s2) any L2 function: A xf = [x2; -2a x2]
H = (1-s1)*s2;   Xfv = [polynomial(0); H];
Axv = applyc(PIE.A,Xfv);
fprintf('hinged velocity block: |A xf(1) - x2| %.2e, |A xf(2) + 2a x2| %.2e\n',cmax(Axv(1)-H),cmax(Axv(2)+2*a*H));
% ---- clamped (library file), both in H^(4,4), alp0 = 0.2
[PDEc,~] = PIETOOLS_PDE_Ex_2D_Plate_Eq(0,{});
PIEc = convert_PIETOOLS_PDE(PDEc);
g = @(v) v^2 - 2*v^3 + v^4;   gpp = @(v) 2 - 12*v + 12*v^2;
G1 = g(s1)*g(s2);   Xfc = [polynomial(576); polynomial(0)];
Txc = applyc(PIEc.T,Xfc);   Axc = applyc(PIEc.A,Xfc);
lap2G1 = 24*g(s2) + 2*gpp(s1)*gpp(s2) + 24*g(s1);
c1 = cmax(Txc(1)-G1);  c2 = cmax(Txc(2));  c3 = cmax(Axc(1));  c4 = cmax(Axc(2)+lap2G1);
fprintf('clamped (both H^(4,4)): |T xf - x1| %.2e, |T xf(2)| %.2e, |A xf(1)| %.2e, |A xf(2) + Lap^2 x1| %.2e\n',c1,c2,c3,c4);
% the velocity block: xf = [0; 576] (x2 = g g, x1 = 0): A xf = [x2; alp0 Lap x2]
Xfv = [polynomial(0); polynomial(576)];
Axv = applyc(PIEc.A,Xfv);   lapG = gpp(s1)*g(s2) + g(s1)*gpp(s2);
fprintf('clamped velocity block: |A xf(1) - x2| %.2e, |A xf(2) - alp0 Lap x2| %.2e\n',cmax(Axv(1)-G1),cmax(Axv(2)-0.2*lapG));

function e = cmax(p)
% largest coefficient magnitude of a polynomial (0 for a numeric zero)
if isa(p,'polynomial'),  e = max(abs(full(p.coefficient(:))));  else,  e = max(abs(double(p(:))));  end
if isempty(e),  e = 0;  end
end

function Px = applyc(P, X)
% apply a container 'opvar' with one block grid cell to the polynomial vector X
C = P.C;
if numel(C)~=1
    fprintf('block grid %s; applying blockwise by rows\n',mat2str(size(C)));
    Px = [];
    for i = 1:size(C,1)
        acc = [];
        for j = 1:size(C,2)
            if isempty(C{i,j}),  continue,  end
            d = size(C{i,j});   % rows x cols of the block
            k0 = sum(cellfun(@(c) size(c,2), C(1,1:j-1)));   % input offset (first row's widths)
            t = apply_sopvar(C{i,j}, X(k0+1:k0+d(2)));
            if isempty(acc),  acc = t;  else,  acc = acc + t;  end
        end
        Px = [Px; acc];
    end
else
    Px = apply_sopvar(C{1,1}, X);
end
end
