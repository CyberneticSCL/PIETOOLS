function [PDE_t,st] = e56_dec(GUI,params)
% E56_DEC: diagnostic copy of PIETOOLS_PDE_Ex_2D_Delayed_Heat_Eq_Fridman
% (library example 56) with x1 and x2 decoupled: the states of 56,
%   x1_t = x1_{s1s1} + x1_{s2s2} + (r-1) x1,   x2_t = -x2_{s3},
%   x1 = x2 = 0 at s1 = 0, pi and s2 = 0, pi;  x2(s3=0) = 0.
% Block diagonal and stable (x1: first mode -0.1; x2: transport out of
% [0,tau] in time tau). r = 2.9, tau = 0.9*1.034726 as in 56; light tier.
% MMP, 12/03/2026.
pvar s1 s2 s3
evalin('base','stability = 1;');
r = 2.9;    tau = 0.9*1.034726;
clear stateNameGenerator
x1 = pde_var([s1;s2],[0,pi;0,pi]);
x2 = pde_var([s1;s2;s3],[0,pi;0,pi;0,tau],[2;2;1]);
PDE_t = [diff(x1,'t')==diff(x1,s1,2)+diff(x1,s2,2)+(r-1)*x1;
         diff(x2,'t')==-diff(x2,s3);
         subs([x1;x2],s1,0)==0;     subs([x1;x2],s1,pi)==0;
         subs([x1;x2],s2,0)==0;     subs([x1;x2],s2,pi)==0;
         subs(x2,s3,0)==0];
st = lpisettings('light');
end
