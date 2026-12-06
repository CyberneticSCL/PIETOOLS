function [PDE_t,st] = e56(GUI,params,flip)
% E56: example 56 as shipped (PIETOOLS_PDE_Ex_2D_Delayed_Heat_Eq_Fridman),
% or with the delayed feedback +x2(s3=tau) (FLIP true, unstable).
% MMP, 12/06/2026.
if nargin<3,  flip = false;  end
[PDE_t,st] = PIETOOLS_PDE_Ex_2D_Delayed_Heat_Eq_Fridman(0,{});
if ~flip,  return,  end
pvar s1 s2 s3
r = 2.9;    tau = 0.9*1.034726;
clear stateNameGenerator
x1 = pde_var([s1;s2],[0,pi;0,pi]);
x2 = pde_var([s1;s2;s3],[0,pi;0,pi;0,tau],[2;2;1]);
PDE_t = [diff(x1,'t')==diff(x1,s1,2)+diff(x1,s2,2)+r*x1+subs(x2,s3,tau);
         diff(x2,'t')==-diff(x2,s3);
         subs([x1;x2],s1,0)==0;     subs([x1;x2],s1,pi)==0;
         subs([x1;x2],s2,0)==0;     subs([x1;x2],s2,pi)==0;
         subs(x2,s3,0)==x1];
end
