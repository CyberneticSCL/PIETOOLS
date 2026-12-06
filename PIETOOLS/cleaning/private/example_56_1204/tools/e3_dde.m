function [PDE_t,st] = e3_dde(GUI,params)
% E3_DDE: the scalar delay equation a' = 0.9 a - a(t-tau) of the first mode
% of 43 and 56, as states in 3 variables with no spatial derivatives: x1 in
% 2 trivial variable(s) on [0,pi], x2 the delay state on [0,tau] in s3;
% tau = 0.9*1.034726 as in 56. Diagnostic for the three-variable refusal of
% e56_nos2.m; light tier. MMP, 12/03/2026.
pvar s1 s2 s3
evalin('base','stability = 1;');
tau = 0.9*1.034726;
clear stateNameGenerator
x1 = pde_var([s1;s2],[0,pi;0,pi],[0;0]);
x2 = pde_var([s1;s2;s3],[0,pi;0,pi;0,tau],[0;0;1]);
PDE_t = [diff(x1,'t')==0.9*x1-subs(x2,s3,tau);
         diff(x2,'t')==-diff(x2,s3);
         subs(x2,s3,0)==x1];
st = lpisettings('light');
end
