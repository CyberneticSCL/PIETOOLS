function [PDE_t,st] = e56_tau0(GUI,params)
% E56_TAU0: diagnostic copy of PIETOOLS_PDE_Ex_2D_Delayed_Heat_Eq_Fridman
% (library example 56) in the limit tau -> 0, where x(t-tau) = x(t):
%   x_t = x_{s1s1} + x_{s2s2} + (r-1) x,  (s1,s2) in [0,pi]^2,  x = 0 on the
% boundary; r = 2.9 as in 56. First mode -2 + 1.9 = -0.1: stable, margin 5 %
% of the first Dirichlet eigenvalue 2. Settings: the light tier, as in 56.
% MMP, 12/03/2026.
pvar s1 s2
evalin('base','stability = 1;');
r = 2.9;
clear stateNameGenerator
x1 = pde_var([s1;s2],[0,pi;0,pi]);
PDE_t = [diff(x1,'t')==diff(x1,s1,2)+diff(x1,s2,2)+(r-1)*x1;
         subs(x1,s1,0)==0;     subs(x1,s1,pi)==0;
         subs(x1,s2,0)==0;     subs(x1,s2,pi)==0];
st = lpisettings('light');
end
