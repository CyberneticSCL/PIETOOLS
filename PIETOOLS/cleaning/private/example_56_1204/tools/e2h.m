function [PDE_t,st] = e2h(GUI,params,flip)
% E2H: the heat equation in one direction with the interior delay of 56,
% x_t = x_{s2s2} + r x - x(t-tau) on [0,pi], Dirichlet BCs, r = 1.9: the
% first mode sin(s2) obeys a' = 0.9 a - a(t-tau), the equation of e2_dde;
% tau = 0.9*1.034726 as in 56. States in 2 variables; light tier.
% FLIP true: + x(t-tau), unstable. MMP, 12/06/2026.
if nargin<3,  flip = false;  end
pvar s2 s3
evalin('base','stability = 1;');
r = 1.9;    tau = 0.9*1.034726;     g = -1;     if flip,  g = 1;  end
clear stateNameGenerator
x1 = pde_var(s2,[0,pi],2);
x2 = pde_var([s2;s3],[0,pi;0,tau],[2;1]);
PDE_t = [diff(x1,'t')==diff(x1,s2,2)+r*x1+g*subs(x2,s3,tau);
         diff(x2,'t')==-diff(x2,s3);
         subs([x1;x2],s2,0)==0;     subs([x1;x2],s2,pi)==0;
         subs(x2,s3,0)==x1];
st = lpisettings('light');
end
