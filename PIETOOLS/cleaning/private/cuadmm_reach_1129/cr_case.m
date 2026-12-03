function [PIE,meta] = cr_case(id)
% [PIE,META] = CR_CASE(ID) builds the PIE of one case of the cuADMM reach
% study of 11/29/2026 (cleaning/private/cuadmm_reach_1129).
%
% INPUT
% - id:   char, the case:
%   'hs3d_N<n>_f<p>'  n coupled 3-D heat fields on [0,1]^3, Dirichlet on
%                 every face, x_t = Lap(x) + A*x with A = r*I +
%                 c*tridiag(1,0,1), c = 1 and r set so that max eig(A) =
%                 (p/100)*lam*, lam* = 3*pi^2 (the least Dirichlet
%                 eigenvalue): stable for p < 100, at the fraction p/100 of
%                 the limit for every n (p = 50 when _f<p> is omitted);
%   'hs2d_N<n>_f<p>'  the same on [0,1]^2, lam* = 2*pi^2;
%   'hs1d_N<n>_f<p>'  the same on [0,1], lam* = pi^2;
%   'io1d_N<n>_f<p>'  'hs1d_N<n>_f<p>' with w in R^n on [0,1], z = int x;
%   'lib3d_coupled'  PIETOOLS_PDE_Ex_3D_Coupled_Heat_Eq at its defaults
%                 (two fields; stable iff |lam| < 16.2174, lam = 1);
%   'io1d'        the plant of bl_b_io1: x_t = x_ss + 0.5*pi^2*x + w,
%                 z = int x, Dirichlet;
%   'io2d'        the plant of bl_b_io2: x_t = 15*x + Lap(x) + w, z = int x,
%                 Dirichlet, with its exact L2 gain;
%   'io3d_N<n>'   the 3-D analogue of 'io1d' with the state of 'hs3d_N<n>':
%                 w in R^n on the cube, z = int x in R^n;
%   'syn1d'       the plant of bl_b_syn1 (w, u, y, z), for the estimator,
%                 controller and well-posedness executives.
%
% OUTPUT
% - PIE:  'pie_struct', initialized;
% - meta: 'struct' with the fields id, dim (spatial dimension), n (state
%         components), lamfrac (fraction of the stability limit, NaN when
%         not defined), gam_exact (NaN when unknown), t_pie (seconds to
%         build the PIE).
t0 = tic;
meta = struct('id',id,'dim',NaN,'n',1,'lamfrac',NaN,'gam_exact',NaN,'t_pie',NaN);
clear stateNameGenerator
tok = regexp(id,'^(hs3d|hs2d|hs1d|io3d|io1d)_N(\d+)(?:_f(\d+))?$','tokens','once');
if ~isempty(tok)
    kind = tok{1};  n = str2double(tok{2});  meta.n = n;
    p = 50;  if numel(tok)>=3 && ~isempty(tok{3}),  p = str2double(tok{3});  end
    c = 1;  T = diag(ones(n-1,1),1) + diag(ones(n-1,1),-1);
    switch kind,  case {'hs1d','io1d'}, lamstar = pi^2;  case 'hs2d', lamstar = 2*pi^2;  otherwise, lamstar = 3*pi^2;  end
    % r so that the largest eigenvalue of A is the fraction p/100 of the limit
    r = (p/100)*lamstar - c*max([eig(T); 0]);
    A = r*eye(n) + c*T;
    meta.lamfrac = max(eig(A))/lamstar;
    if strcmp(kind,'hs1d')                  % 'hs1d_N<n>_f<p>': on [0,1], lam* = pi^2
        pvar s t
        x = pde_var(n,s,[0,1]);   meta.dim = 1;
        PDE = [diff(x,t,1)==diff(x,s,2)+A*x;  subs(x,s,0)==0;  subs(x,s,1)==0];
    elseif strcmp(kind,'io1d')              % 'io1d_N<n>_f<p>': hs1d with w in R^n on [0,1], z = int x
        pvar s t
        x = pde_var(n,s,[0,1]);   w = pde_var('in',n,s,[0,1]);   z = pde_var('out',n);   meta.dim = 1;
        PDE = [diff(x,t,1)==diff(x,s,2)+A*x+w;  z==int(x,s,[0,1]);  subs(x,s,0)==0;  subs(x,s,1)==0];
    elseif strcmp(kind,'hs2d')
        pvar s1 s2 t
        x = pde_var(n,[s1;s2],[0,1;0,1]);   meta.dim = 2;
        PDE = [diff(x,t,1)==diff(x,s1,2)+diff(x,s2,2)+A*x;
               subs(x,s1,0)==0; subs(x,s1,1)==0; subs(x,s2,0)==0; subs(x,s2,1)==0];
    else
        pvar s1 s2 s3 t
        dom = [0,1;0,1;0,1];
        x = pde_var(n,[s1;s2;s3],dom);      meta.dim = 3;
        rhs = diff(x,s1,2)+diff(x,s2,2)+diff(x,s3,2)+A*x;
        bcs = [subs(x,s1,0)==0; subs(x,s1,1)==0; subs(x,s2,0)==0;
               subs(x,s2,1)==0; subs(x,s3,0)==0; subs(x,s3,1)==0];
        if strcmp(kind,'hs3d')
            PDE = [diff(x,t,1)==rhs; bcs];
        else
            w = pde_var('in',n,[s1;s2;s3],dom);
            z = pde_var('out',n);
            PDE = [diff(x,t,1)==rhs+w; z==int(x,[s1;s2;s3],dom); bcs];
        end
    end
    PIE = initialize(convert(PDE));
else
    switch id
        case 'lib3d_coupled'
            PDE = PIETOOLS_PDE_Ex_3D_Coupled_Heat_Eq(0,{});
            PIE = initialize(convert(PDE));
            meta.dim = 3;   meta.n = 2;   meta.lamfrac = 1/16.2174;
        case 'io1d'
            pvar s t
            x = pde_var(1,s,[0,1]);   w = pde_var('in',1,s,[0,1]);   z = pde_var('out',1);
            PDE = [diff(x,t,1)==diff(x,s,2)+0.5*pi^2*x+w; z==int(x,s,[0,1]);
                   subs(x,s,0)==0;  subs(x,s,1)==0];
            PIE = initialize(convert(PDE));   meta.dim = 1;
        case 'io2d'
            pvar s1 s2 t
            nu = 1;  rr = 15;
            x = pde_var(1,[s1;s2],[0,1;0,1]);   w = pde_var('in',1,[s1;s2],[0,1;0,1]);
            z = pde_var('out',1);
            PDE = [diff(x,t,1)==rr*x+nu*(diff(x,s1,2)+diff(x,s2,2))+w;
                   z==int(x,[s1;s2],[0,1;0,1]);
                   subs(x,s1,0)==0; subs(x,s1,1)==0; subs(x,s2,0)==0; subs(x,s2,1)==0];
            PIE = initialize(convert(PDE));   meta.dim = 2;
            % exact gain, as bl_b_io2
            Mm = 10;  Nn = 10;
            mu_mn   = nu*pi^2*((2*(1:Mm)'-1).^2 + (2*(1:Nn)-1).^2);
            mn_fact = ((2*(1:Mm)'-1)).*((2*(1:Nn)-1));
            meta.gam_exact = (8/(pi^2))*sqrt(sum((1./((mu_mn-rr).*mn_fact)).^2,'all'));
        case 'syn1d'
            pvar s t
            x = pde_var(1,s,[0,1]);   w = pde_var('in',1,s,[0,1]);
            u = pde_var('control',1);   y = pde_var('sense',1);   z = pde_var('out',2);
            PDE = [diff(x,t,1)==diff(x,s,2)+0.5*pi^2*x+w+u; z==[int(x,s,[0,1]); u];
                   y==int(x,s,[0,1]);  subs(x,s,0)==0;  subs(x,s,1)==0];
            PIE = initialize(convert(PDE));   meta.dim = 1;
        otherwise
            error('cr_case:id','unknown case %s',id);
    end
end
meta.t_pie = toc(t0);
end
