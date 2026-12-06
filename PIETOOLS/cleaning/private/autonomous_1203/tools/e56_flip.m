function [PDE_t,st] = e56_flip(GUI,params)
% E56_FLIP: diagnostic copy of PIETOOLS_PDE_Ex_2D_Delayed_Heat_Eq_Fridman
% (library example 56) with the sign of the delayed feedback flipped:
%   x1_t = x1_{s1s1} + x1_{s2s2} + r x1 + x2(t,s1,s2,s3=tau),  x2_t = -x2_{s3},
% the boundary conditions of 56. First mode a' = 0.9 a + a(t-tau): unstable
% for every tau >= 0, so no stability certificate exists; a certificate
% would indicate a sign error in the conversion of the delayed term.
% r = 2.9, tau = 0.9*1.034726 as in 56; light tier. MMP, 12/03/2026.
pvar s1 s2 s3
evalin('base','stability = 1;');
r = 2.9;    tau = 0.9*1.034726;
clear stateNameGenerator
x1 = pde_var([s1;s2],[0,pi;0,pi]);
x2 = pde_var([s1;s2;s3],[0,pi;0,pi;0,tau],[2;2;1]);
PDE_t = [diff(x1,'t')==diff(x1,s1,2)+diff(x1,s2,2)+r*x1+subs(x2,s3,tau);
         diff(x2,'t')==-diff(x2,s3);
         subs([x1;x2],s1,0)==0;     subs([x1;x2],s1,pi)==0;
         subs([x1;x2],s2,0)==0;     subs([x1;x2],s2,pi)==0;
         subs(x2,s3,0)==x1];
st = lpisettings('light');
end
