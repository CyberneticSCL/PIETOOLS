function [PDE_t,st] = e56_nos2(GUI,params)
% E56_NOS2: diagnostic copy of PIETOOLS_PDE_Ex_2D_Delayed_Heat_Eq_Fridman
% (library example 56) without derivatives in s2:
%   x1_t = x1_{s1s1} + (r-1) x1 - x2(t,s1,s2,s3=tau),   x2_t = -x2_{s3},
%   x1 = x2 = 0 at s1 = 0, pi;  x2(s3=0) = x1;  (s1,s2) in [0,pi]^2.
% For each s2 this is the 1-D twin 43 (c = 1, a0 = 1.9, a1 = 1); first mode
% a' = 0.9 a - a(t-tau), as in 56. r = 2.9, tau = 0.9*1.034726 as in 56;
% light tier. A PIE in three variables with the delay structure of 43.
% MMP, 12/03/2026.
pvar s1 s2 s3
evalin('base','stability = 1;');
r = 2.9;    tau = 0.9*1.034726;
clear stateNameGenerator
x1 = pde_var([s1;s2],[0,pi;0,pi],[2;0]);
x2 = pde_var([s1;s2;s3],[0,pi;0,pi;0,tau],[2;0;1]);
PDE_t = [diff(x1,'t')==diff(x1,s1,2)+(r-1)*x1-subs(x2,s3,tau);
         diff(x2,'t')==-diff(x2,s3);
         subs([x1;x2],s1,0)==0;     subs([x1;x2],s1,pi)==0;
         subs(x2,s3,0)==x1];
st = lpisettings('light');
end
