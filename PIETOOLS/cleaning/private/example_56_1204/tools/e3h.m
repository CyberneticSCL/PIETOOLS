function [PDE_t,st] = e3h(GUI,params,flip)
% E3H: E2H with a trivial direction s1 on [0,pi] (no derivative in s1):
% heat in s2, delay in s3; between e3_dde (no heat) and 56 (heat in s1
% and s2). States in 3 variables; light tier. FLIP true: + x(t-tau),
% unstable. MMP, 12/06/2026.
if nargin<3,  flip = false;  end
pvar s1 s2 s3
evalin('base','stability = 1;');
r = 1.9;    tau = 0.9*1.034726;     g = -1;     if flip,  g = 1;  end
clear stateNameGenerator
x1 = pde_var([s1;s2],[0,pi;0,pi],[0;2]);
x2 = pde_var([s1;s2;s3],[0,pi;0,pi;0,tau],[0;2;1]);
PDE_t = [diff(x1,'t')==diff(x1,s2,2)+r*x1+g*subs(x2,s3,tau);
         diff(x2,'t')==-diff(x2,s3);
         subs([x1;x2],s2,0)==0;     subs([x1;x2],s2,pi)==0;
         subs(x2,s3,0)==x1];
st = lpisettings('light');
end
