function [PDE_t,st] = e56_nos2b(GUI,params)
% E56_NOS2B: e56_nos2.m with the variables reordered as in 43 plus a
% trivial last direction: s1 space (second order), s2 delay (first order,
% [0,tau]), s3 trivial ([0,pi], no derivatives):
%   x1_t = x1_{s1s1} + (r-1) x1 - x2(t,s1,s2=tau,s3),   x2_t = -x2_{s2},
%   x1 = x2 = 0 at s1 = 0, pi;  x2(s2=0) = x1.
% For each s3 the 1-D twin 43. r = 2.9, tau = 0.9*1.034726 as in 56; light
% tier. MMP, 12/03/2026.
pvar s1 s2 s3
evalin('base','stability = 1;');
r = 2.9;    tau = 0.9*1.034726;
clear stateNameGenerator
x1 = pde_var([s1;s3],[0,pi;0,pi],[2;0]);
x2 = pde_var([s1;s2;s3],[0,pi;0,tau;0,pi],[2;1;0]);
PDE_t = [diff(x1,'t')==diff(x1,s1,2)+(r-1)*x1-subs(x2,s2,tau);
         diff(x2,'t')==-diff(x2,s2);
         subs([x1;x2],s1,0)==0;     subs([x1;x2],s1,pi)==0;
         subs(x2,s2,0)==x1];
st = lpisettings('light');
end
