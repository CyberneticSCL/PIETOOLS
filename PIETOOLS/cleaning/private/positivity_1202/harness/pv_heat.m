function T = pv_heat(N,bc,dom)
% T = PV_HEAT(N,BC,DOM) the operator T of the PIE of u_t = sum_i u_{s_i s_i}
% on the box DOM (N x 2, default [0,1]^N), with in direction i the
% conditions BC{i}: 'DD' (u = 0 at both ends), 'DN' (u = 0 at a_i, u_s = 0
% at b_i) or 'ND'. T maps the fundamental state u_{s_1 s_1 ... s_N s_N} to
% u: T = T_N ... T_1, T_i the inverse of d^2/ds_i^2 under BC{i}, negative
% definite, with largest |eigenvalue| 1/pi^2 (DD) or 4/pi^2 (DN, ND) on
% [0,1].
% MMP, 12/02/2026.
if nargin<3 || isempty(dom),    dom = repmat([0 1],N,1);    end
pvar t s1 s2 s3
sv = [s1;s2;s3];    X = sv(1:N);
u = pde_var('state',1,X,dom);
rhs = diff(u,X(1),2);
for i = 2:N,    rhs = rhs + diff(u,X(i),2);     end
PDE = diff(u,t)==rhs;
for i = 1:N
    for side = 1:2
        if bc{i}(side)=='D',    PDE = [PDE; subs(u,X(i),dom(i,side))==0];                   %#ok<AGROW>
        else,                   PDE = [PDE; subs(diff(u,X(i)),X(i),dom(i,side))==0];        %#ok<AGROW>
        end
    end
end
evalc('PIE = convert(PDE,''pie'');');
T = PIE.T;
end
