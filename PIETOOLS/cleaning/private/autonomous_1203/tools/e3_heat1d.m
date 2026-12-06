function [PDE_t,st] = e3_heat1d(GUI,params)
% E3_HEAT1D: the 1-D heat equation x_t = x_{s1s1} + 0.9 x on [0,pi] with
% x = 0 at s1 = 0, pi, as a state in 3 variables with no derivatives in
% the others (each on [0,pi]): a family of stable 1-D systems (first mode
% -0.1). Diagnostic for the three-variable refusal of e56_nos2.m; light tier.
% MMP, 12/03/2026.
pvar s1 s2 s3
evalin('base','stability = 1;');
clear stateNameGenerator
x = pde_var([s1;s2;s3],[0,pi;0,pi;0,pi],[2;0;0]);
PDE_t = [diff(x,'t')==diff(x,s1,2)+0.9*x;
         subs(x,s1,0)==0;     subs(x,s1,pi)==0];
st = lpisettings('light');
end
