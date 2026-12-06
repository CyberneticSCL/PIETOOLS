function [PIE,tr] = ds_sys(kind,dom,lam,ver)
% [PIE,TR] = DS_SYS(KIND,DOM,LAM,VER) the PIE of a PDE whose stability
% threshold or L2 gain is known in closed form, on the box DOM (nv x 2,
% rows [a_k, a_k + L_k]), with reaction coefficient LAM:
%   'D'   u_t = u_ss + lam u, u(a) = u(a+L) = 0;
%         stable iff lam < lam* = pi^2/L^2;
%   'R'   u_t = u_ss + lam u, u(a) = 0, u_s(a+L) + u(a+L) = 0;
%         lam* = k^2, k the least positive root of k cos(kL) + sin(kL) = 0;
%   'G'   u_t = u_ss + lam u + w(t), z = int_a^{a+L} u ds, Dirichlet ends;
%         for lam < pi^2/L^2 the L2 gain is gam* = G(0) = int g, -g'' - lam g
%         = 1, g(a) = g(a+L) = 0 (B = C', so |G(i om)| <= G(0) mode by
%         mode): gam* = ((2/k) tan(kL/2) - L)/lam, k = sqrt(lam), and L^3/12
%         at lam = 0;
%   'D2'  u_t = u_xx + u_yy + lam u on the rectangle, Dirichlet on every
%         edge; lam* = pi^2 (1/L_1^2 + 1/L_2^2).
% VER 'a' poses the PDE on DOM; VER 'b' on [0,1]^nv by the exact change of
% variables s_k = a_k + L_k xi_k (u_ss = u_xixi/L^2, u_s = u_xi/L, ds = L dxi),
% with the same spectrum and gain.
% TR: struct with fields lamstar (NaN for 'G'), gam (NaN unless 'G'),
% desc.
% MMP, 12/03/2026.
pvar t s x y
a = dom(:,1);   L = dom(:,2) - dom(:,1);
if strcmp(ver,'b'),     d = repmat([0 1],size(dom,1),1);    c2 = 1./L.^2;   c1 = 1./L;  cz = L;
else,                   d = dom;                            c2 = ones(size(L)); c1 = ones(size(L)); cz = ones(size(L));
end
tr = struct('lamstar',NaN,'gam',NaN,'desc','');
switch kind
    case 'D'
        u = pde_var('state',1,s,d);
        PDE = [diff(u,t)==c2*diff(u,s,2)+lam*u; subs(u,s,d(1))==0; subs(u,s,d(2))==0];
        tr.lamstar = pi^2/L^2;
        tr.desc = sprintf('u_t = %.6g u_ss + %.6g u on [%g,%g], Dirichlet',c2,lam,d(1),d(2));
    case 'R'
        u = pde_var('state',1,s,d);
        PDE = [diff(u,t)==c2*diff(u,s,2)+lam*u; subs(u,s,d(1))==0;
               c1*subs(diff(u,s),s,d(2))+subs(u,s,d(2))==0];
        f = @(k) k.*cos(k*L) + sin(k*L);
        k = fzero(f,[pi/(2*L)*(1+1e-12), pi/L*(1-1e-12)]);
        tr.lamstar = k^2;
        tr.desc = sprintf('u_t = %.6g u_ss + %.6g u on [%g,%g], u = 0 left, %.6g u_s + u = 0 right',c2,lam,d(1),d(2),c1);
    case 'G'
        u = pde_var('state',1,s,d);     w = pde_var('in',1);    z = pde_var('out',1);
        PDE = [diff(u,t)==c2*diff(u,s,2)+lam*u+w; z==cz*int(u,s,d);
               subs(u,s,d(1))==0; subs(u,s,d(2))==0];
        tr.lamstar = pi^2/L^2;
        if lam==0,  tr.gam = L^3/12;
        else,       k = sqrt(lam);  tr.gam = ((2/k)*tan(k*L/2) - L)/lam;
        end
        tr.desc = sprintf('u_t = %.6g u_ss + %.6g u + w, z = %.6g int u, on [%g,%g], Dirichlet',c2,lam,cz,d(1),d(2));
    case 'D2'
        u = pde_var('state',1,[x;y],d);
        PDE = [diff(u,t)==c2(1)*diff(u,x,2)+c2(2)*diff(u,y,2)+lam*u;
               subs(u,x,d(1,1))==0; subs(u,x,d(1,2))==0; subs(u,y,d(2,1))==0; subs(u,y,d(2,2))==0];
        tr.lamstar = pi^2*(1/L(1)^2 + 1/L(2)^2);
        tr.desc = sprintf('u_t = %.6g u_xx + %.6g u_yy + %.6g u on [%g,%g]x[%g,%g], Dirichlet', ...
                          c2(1),c2(2),lam,d(1,1),d(1,2),d(2,1),d(2,2));
    otherwise
        error('ds_sys:kind','Unknown kind %s.',kind);
end
evalc('PIE = convert(PDE,''pie'');');
end
