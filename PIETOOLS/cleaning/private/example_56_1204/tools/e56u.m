function [PDE_t,st] = e56u(GUI,params,flip)
% E56U: example 56 carried to the unit box by s = pi*u in s1 and s2:
% x_t = (x_{s1s1} + x_{s2s2})/pi^2 + r x - x(t-tau), (s1,s2) in [0,1]^2,
% r = 2.9, tau = 0.9 tau*; the same spectrum. Light tier. FLIP true:
% + x(t-tau), unstable. MMP, 12/06/2026.
if nargin<3,  flip = false;  end
pvar s1 s2 s3
evalin('base','stability = 1;');
r = 2.9;    tau = 0.9*1.034726;     g = -1;     if flip,  g = 1;  end
clear stateNameGenerator
x1 = pde_var([s1;s2],[0,1;0,1],[2;2]);
x2 = pde_var([s1;s2;s3],[0,1;0,1;0,tau],[2;2;1]);
PDE_t = [diff(x1,'t')==(1/pi^2)*diff(x1,s1,2)+(1/pi^2)*diff(x1,s2,2)+r*x1+g*subs(x2,s3,tau);
         diff(x2,'t')==-diff(x2,s3);
         subs([x1;x2],s1,0)==0;     subs([x1;x2],s1,1)==0;
         subs([x1;x2],s2,0)==0;     subs([x1;x2],s2,1)==0;
         subs(x2,s3,0)==x1];
st = lpisettings('light');
end
