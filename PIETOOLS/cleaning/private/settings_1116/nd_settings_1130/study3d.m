function study3d(label)
% STUDY3D(LABEL) runs one case of the 3-D settings matrix and appends a
% row to results.csv in this folder (diary <LABEL>_diary.log beside it).
% LABEL = '<plant>_<exec>_<tier>[_<variants>]':
%   plant   ex53 ex54 ex55 (library 3-D diffusion examples), ex73 (damped
%           wave), ex74 (transport with reaction), ex75 (reaction-diffusion
%           with disturbance and sensed output); ctrl (the control plant
%           x_t = Lap x + pi^2 x + prod s_k(1-s_k) w + u, z = [int x; u],
%           y = int x, Dirichlet, in 3 variables); tr1, tr2 (transport with
%           reaction in 1 and 2 variables, as example 74);
%   exec    stabP, stabQ (PIETOOLS_stability 'P', 'Q'), hinfP
%           (PIETOOLS_Hinf_gain 'P'), hest (PIETOOLS_Hinf_estimator),
%           hctrl (PIETOOLS_Hinf_control), h2n (PIETOOLS_H2_norm), wp
%           (PIETOOLS_well_posedness);
%   tier    stripped, light, heavy, custom, veryheavy, extreme;
%   variants, joined by '+', each on the 3-D entry: dD0 (lpi.ineq.dD 0),
%           dD1, cap1, cap2, capn (sop.cap_delta 1, 2, NaN), len1 (storage
%           len_com [1 1 1] and b theta-length 1), len3 (both 3), f1
%           (psatz 'faces1'), fa (psatz 'auto'), dwf0, dwf1, dwf2
%           (sop.dw_feas), dwP0, dwP1, dwP2 (sop.dw_P), r1, r2
%           (max_raise_feas and max_raise), wmin2 (lpi.ineq.wmin 2), degQ2
%           (sop.deg_Q{e} = [2 2 2]), lamX (plant parameter lam = X, e.g.
%           lam3), aX (wave damping a = X; a00 undamped); wav1, wav2, wav3 (the wave of the paper's Example 1 in 1, 2, 3 variables).
% The executive runs with its raise loop; the runner outside this
% function stops a run on time or memory, and a stopped run leaves no
% row (note the stop by hand).
here = fileparts(mfilename('fullpath'));
diary(fullfile(here,[label '_diary.log']));
root = 'C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS';   % the workstation
if ~ispc,   root = '/scratch/mpeet/pietools/nd1130/PIETOOLS';   end         % Sol
if isempty(which('poslpivar')),  run(fullfile(root,'pietools_path_update.m'));  end
warning('off','sopvar:noncanonicalMultiplier');
warning('off','sdopvar:noncanonicalMultiplier');
fprintf('--- %s (%s)\n',label,datestr(now,'yyyy-mm-dd HH:MM:SS'));
parts = strsplit(label,'_');
plant = parts{1};   ex = parts{2};   tier = parts{3};
vars = {};  if numel(parts)>=4,     vars = strsplit(strjoin(parts(4:end),'_'),'+');     end
% Plant parameters among the variants
params = {};
for k = 1:numel(vars)
    v = vars{k};
    if startsWith(v,'lam'),     params{end+1} = ['lam=' v(4:end) ';'];    end %#ok<AGROW>
    if strcmp(v,'dir'),         params{end+1} = 'dirichlet=1;';   end %#ok<AGROW>   % ex73 with Dirichlet on every face (12/01)
    if strcmp(v,'mix'),         params{end+1} = 'mixed=1;';   end %#ok<AGROW>   % the former ex73 file (before 12/01): the conditions of example 53
    if strcmp(v,'h2'),          params{end+1} = 'h2=1;';      end %#ok<AGROW>   % wav1, wav2 with x2 in H2
    if strcmp(v,'obs'),         params{end+1} = 'obs=1;';     end %#ok<AGROW>   % wav1, wav2 with a sensed output y = int x1
    if startsWith(v,'sg') && all(isstrprop(v(3:end),'digit')),   params{end+1} = ['sig=' v(3:end) ';'];   end %#ok<AGROW>   % plsc: the velocity scale
    if strcmp(v,'ctl'),         params{end+1} = 'ctl=1;';     end %#ok<AGROW>   % wav1, wav2 with a weighted control u, z = [int x1; u]
    if startsWith(v,'a') && numel(v)>2 && all(isstrprop(v(2:end),'digit')), params{end+1} = ['a=' v(2:end) ';']; end %#ok<AGROW>  % a10 = damping 10; a1-a4 are storage variants
end
% The plant and its reference
ref = NaN;  refkind = '';
pvar s1 s2 s3
clear stateNameGenerator
switch plant
    case 'ex53',    PDE = PIETOOLS_PDE_Ex_3D_Reaction_Diffusion_Eq(0,params);
    case 'ex54',    PDE = PIETOOLS_PDE_Ex_3D_Advection_Diffusion_Eq(0,params);
    case 'ex55',    PDE = PIETOOLS_PDE_Ex_3D_Coupled_Heat_Eq(0,params);
    case 'plate'    % the clamped Kirchhoff plate with structural damping alp0 = 0.2 (Jagt and Peet 2025, Sec. 7.2.3; the paper: rate >= 3.6328)
        PDE = PIETOOLS_PDE_Ex_2D_Plate_Eq(0,params);
    case 'plsc'     % the clamped plate of PIETOOLS_PDE_Ex_2D_Plate_Eq with the velocity scaled: u = [w; w_t/sig] (a diagonal similarity: same LPI feasibility and rate, other conditioning)
        sig = 1;    alp0 = 0.2;
        for k = 1:numel(params), if startsWith(params{k},'sig='), sig = str2double(params{k}(5:end-1)); end, end
        u = pde_var(2,[s1;s2],[0,1;0,1],[4;4]);
        PDE = [diff(u,'t')==[0,sig;0,0]*u - [0,0;1/sig,0]*(diff(u,s1,4)+2*diff(u,[s1;s2],[2;2])+diff(u,s2,4)) ...
                            + [0,0;0,alp0]*(diff(u,s1,2)+diff(u,s2,2));
               subs(u,s1,0)==0;     subs(diff(u,s1),s1,0)==0;
               subs(u,s1,1)==0;     subs(diff(u,s1),s1,1)==0;
               subs(u,s2,0)==0;     subs(diff(u,s2),s2,0)==0;
               subs(u,s2,1)==0;     subs(diff(u,s2),s2,1)==0];
    case 'ex73'
        % Since 12/01 the file has both states in H2 with Dirichlet at 0 and
        % Neumann at 1 (variant dir: Dirichlet on every face); rows before
        % 12/01 01:10 are the former file (x2 in L2, Dirichlet on every face)
        PDE = PIETOOLS_PDE_Ex_3D_Damped_Wave_Eq(0,params);
        a = 1;  for k = 1:numel(params), if startsWith(params{k},'a='), a = str2double(params{k}(3:end-1)); end, end
        dir = any(strcmp(vars,'dir'));
        if a==1 && dir,     ref = 0.0684307;    refkind = 'Hinf norm (L2 input; modal peak; Dirichlet)';
        elseif a==2 && dir, ref = 0.0363921;    refkind = 'Hinf norm (L2 input; modal peak; Dirichlet)';
        elseif a==1,        ref = 0.145568;     refkind = 'Hinf norm (L2 input; modal peak; DN every direction)';
        elseif a==2,        ref = 0.0999485;    refkind = 'Hinf norm (L2 input; static; DN every direction)';   end
    case 'ex74'
        PDE = PIETOOLS_PDE_Ex_3D_Transport_Reaction_Eq(0,params);
        lam = 1;  for k = 1:numel(params), if startsWith(params{k},'lam='), lam = str2double(params{k}(5:end-1)); end, end
        ref = trgain(3,lam);
        refkind = 'static gain (L2 input; quadrature)';
    case 'ex75'
        PDE = PIETOOLS_PDE_Ex_3D_Reaction_Diffusion_Disturbance(0,params);
        if isempty(params),     ref = 0.0540507;    refkind = 'static gain (L2 input; modal series)';   end
    case {'tr1','tr2'}
        % Transport with reaction in 1 or 2 variables (the 3-D one is
        % example 74): x_t = -(sum_k x_{s_k}) + lam x + w, z = int x, zero
        % inflow; static gain with m = min(s_k), density n (1-m)^(n-1)
        n = str2double(plant(3));   lam = 1;
        for k = 1:numel(params), if startsWith(params{k},'lam='), lam = str2double(params{k}(5:end-1)); end, end
        s = [s1;s2];    s = s(1:n);     dom = repmat([0 1],n,1);
        x = pde_var(1,s,dom);   w = pde_var('in',1,s,dom);   z = pde_var('out',1);
        rhs = -diff(x,s(1));
        for k = 2:n,    rhs = rhs - diff(x,s(k));    end
        rhs = rhs + lam*x + w;
        PDE = [diff(x,'t')==rhs;    z==int(x,s,dom)];
        for k = 1:n,    PDE = [PDE; subs(x,s(k),0)==0];    end %#ok<AGROW>
        ref = trgain(n,lam);
        %
        refkind = 'static gain (L2 input; quadrature)';
    case {'tra1','tra2'}
        % Transport with reaction in the first K of the 3 variables, on the
        % 3-D domain (no derivative or condition in the other directions):
        % x_t = -(sum_{k<=K} x_{s_k}) + lam x + w, z = int x, zero inflow
        K = str2double(plant(4));   lam = 1;
        for k = 1:numel(params), if startsWith(params{k},'lam='), lam = str2double(params{k}(5:end-1)); end, end
        s = [s1;s2;s3];     dom = repmat([0 1],3,1);
        x = pde_var(1,s,dom);   w = pde_var('in',1,s,dom);   z = pde_var('out',1);
        rhs = -diff(x,s(1));
        for k = 2:K,    rhs = rhs - diff(x,s(k));    end
        rhs = rhs + lam*x + w;
        PDE = [diff(x,'t')==rhs;    z==int(x,s,dom)];
        for k = 1:K,    PDE = [PDE; subs(x,s(k),0)==0];    end %#ok<AGROW>
        refkind = 'none';
    case 'ctrl2'
        % The control plant on the conditions of example 53 (DD, DN, ND) with
        % a kernel-free disturbance, as example 75 plus the input u:
        % x_t = Lap x + lam x + w + u, z = [int x; u], y = int x
        lam = 1;
        for k = 1:numel(params), if startsWith(params{k},'lam='), lam = str2double(params{k}(5:end-1)); end, end
        s = [s1;s2;s3];     dom = [0,1;0,1;0,1];
        x = pde_var(1,s,dom);   w = pde_var('in',1,s,dom);   u = pde_var('control',1);
        y = pde_var('sense',1); z = pde_var('out',2);
        PDE = [diff(x,'t')==diff(x,s1,2)+diff(x,s2,2)+diff(x,s3,2)+lam*x+w+u;
               z==[int(x,s,dom); u];    y==int(x,s,dom);
               subs(x,s1,0)==0;               subs(x,s1,1)==0;
               subs(x,s2,0)==0;               subs(diff(x,s2),s2,1)==0;
               subs(diff(x,s3),s3,0)==0;      subs(x,s3,1)==0];
        refkind = 'none';
    case {'ctrl3','c2d','c2dL'}
        % Control-synthesis diagnostics: ctrl3 = ctrl2 with a uniform (finite-
        % dimensional) disturbance w(t); c2d = the 2-D twin of ctrl2 (DD, DN)
        % with a uniform w; c2dL = the 2-D twin with w in L2
        lam = 1;
        for k = 1:numel(params), if startsWith(params{k},'lam='), lam = str2double(params{k}(5:end-1)); end, end
        if strcmp(plant,'ctrl3'),   s = [s1;s2;s3];     dom = [0,1;0,1;0,1];
        else,                       s = [s1;s2];        dom = [0,1;0,1];        end
        x = pde_var(1,s,dom);
        if strcmp(plant,'c2dL'),    w = pde_var('in',1,s,dom);   else,   w = pde_var('in',1);    end
        u = pde_var('control',1);   y = pde_var('sense',1); z = pde_var('out',2);
        rhs = diff(x,s1,2)+diff(x,s2,2)+lam*x+w+u;
        if strcmp(plant,'ctrl3'),   rhs = rhs + diff(x,s3,2);   end
        PDE = [diff(x,'t')==rhs;    z==[int(x,s,dom); u];    y==int(x,s,dom);
               subs(x,s1,0)==0;               subs(x,s1,1)==0;
               subs(x,s2,0)==0;               subs(diff(x,s2),s2,1)==0];
        if strcmp(plant,'ctrl3'),   PDE = [PDE; subs(diff(x,s3),s3,0)==0;      subs(x,s3,1)==0];    end
        refkind = 'none';
    case {'c1d','c1dL'}
        % 1-D control diagnostics: x_t = x_ss + lam x + w + u on [0,1],
        % Dirichlet, z = [int x; u], y = int x; w uniform (c1d) or in L2 (c1dL)
        lam = 1;
        for k = 1:numel(params), if startsWith(params{k},'lam='), lam = str2double(params{k}(5:end-1)); end, end
        x = pde_var(1,s1,[0,1]);
        if strcmp(plant,'c1dL'),    w = pde_var('in',1,s1,[0,1]);    else,   w = pde_var('in',1);    end
        u = pde_var('control',1);   y = pde_var('sense',1); z = pde_var('out',2);
        PDE = [diff(x,'t')==diff(x,s1,2)+lam*x+w+u;    z==[int(x,s1,[0,1]); u];    y==int(x,s1,[0,1]);
               subs(x,s1,0)==0;    subs(x,s1,1)==0];
        refkind = 'none';
    case {'c1dW','c2dW','ctrl4'}
        % Control plants with the weighted finite-dimensional disturbance of
        % test_executives, prod_k s_k (1 - s_k) w(t), in 1, 2 or 3 variables
        % (conditions DD; DD, DN; DD, DN, ND), lam the reaction
        lam = 1;
        for k = 1:numel(params), if startsWith(params{k},'lam='), lam = str2double(params{k}(5:end-1)); end, end
        nd = 1 + strcmp(plant,'c2dW') + 2*strcmp(plant,'ctrl4');
        s = [s1;s2;s3];     s = s(1:nd);    dom = repmat([0,1],nd,1);
        x = pde_var(1,s,dom);   w = pde_var('in',1);   u = pde_var('control',1);
        y = pde_var('sense',1); z = pde_var('out',2);
        wt = s1*(1-s1);     rhs = diff(x,s1,2);
        if nd>=2,   wt = wt*s2*(1-s2);  rhs = rhs + diff(x,s2,2);  end
        if nd>=3,   wt = wt*s3*(1-s3);  rhs = rhs + diff(x,s3,2);  end
        PDE = [diff(x,'t')==rhs+lam*x+wt*w+u;    z==[int(x,s,dom); u];    y==int(x,s,dom);
               subs(x,s1,0)==0;    subs(x,s1,1)==0];
        if nd>=2,   PDE = [PDE; subs(x,s2,0)==0;               subs(diff(x,s2),s2,1)==0];   end
        if nd>=3,   PDE = [PDE; subs(diff(x,s3),s3,0)==0;      subs(x,s3,1)==0];           end
        refkind = 'none';
    case {'wave2','wave2m'}
        % The 3-D damped wave in the formulation of the 2-D library example:
        % x1 = u, x2 = u_t both second-order differentiable with Dirichlet
        % conditions (wave2m: the conditions of example 53: DD, DN, ND), c = 1, a the
        % damping (params 'a=..'), w distributed, z = int x1
        a = 1;
        for k = 1:numel(params), if startsWith(params{k},'a='), a = str2double(params{k}(3:end-1)); end, end
        s = [s1;s2;s3];     dom = [0,1;0,1;0,1];
        x1 = pde_var(1,s,dom);   x2 = pde_var(1,s,dom,[2;2;2]);
        w = pde_var('in',1,s,dom);   z = pde_var('out',1);
        PDE = [diff(x1,'t')==x2;
               diff(x2,'t')==diff(x1,s1,2)+diff(x1,s2,2)+diff(x1,s3,2) - 2*a*x2 + w;
               z==int(x1,s,dom)];
        if strcmp(plant,'wave2')
            PDE = [PDE; subs([x1;x2],s1,0)==0;   subs([x1;x2],s1,1)==0;
                        subs([x1;x2],s2,0)==0;   subs([x1;x2],s2,1)==0;
                        subs([x1;x2],s3,0)==0;   subs([x1;x2],s3,1)==0];
            if a==1,    ref = 0.0684307;  refkind = 'Hinf norm (L2 input; modal peak)';    end
        else
            PDE = [PDE; subs([x1;x2],s1,0)==0;               subs([x1;x2],s1,1)==0;
                        subs([x1;x2],s2,0)==0;               subs(diff([x1;x2],s2),s2,1)==0;
                        subs(diff([x1;x2],s3),s3,0)==0;      subs([x1;x2],s3,1)==0];
            % The conditions of example 53 (DD, DN, ND): the old file's mixed = 1 reference
            % (the plant with DN in every direction is ex73 since 12/01: 0.145568)
            if a==1,    ref = 0.0995004;  refkind = 'Hinf norm (L2 input; modal peak; conditions of ex53)';    end
        end
    case 'wav1r'    % the damped 1-D wave (Dirichlet at 0, Neumann at 1) in characteristic variables p = u_t + u_s, q = u_t - u_s (the energy (|p|^2 + |q|^2)/2 is the L2 norm of the state; u_t = 0 at both ends: p(1) = -q(1), q(0) = -p(0)); z = int (1-s)(p-q)/2 = int u; variants obs (y = int (p+q)/2 = int u_t), ctl (weighted u, z = [int u; u])
        a = 1;
        for k = 1:numel(params), if startsWith(params{k},'a='), a = str2double(params{k}(3:end-1)); end, end
        obs = any(strcmp(params,'obs=1;'));     ctl = any(strcmp(params,'ctl=1;'));
        p = pde_var(1,s1,[0,1],1);   q = pde_var(1,s1,[0,1],1);
        w = pde_var('in',1,s1,[0,1]);
        zi = int(0.5*(1-s1)*(p-q),s1,[0,1]);   % (a pde term takes no division)
        if ctl
            u = pde_var('control',1);   z = pde_var('out',2);   b = s1*(1-s1)*u;
            if any(strcmp(vars,'wt')),  w = pde_var('in',1);   w = s1*(1-s1)*w;   end    % variant wt: w(t) through the weight (the dual control LPI needs B vanishing at the Dirichlet end)
            PDE = [diff(p,'t')==diff(p,s1) - a*(p+q) + w + b;   diff(q,'t')==-diff(q,s1) - a*(p+q) + w + b;   z==[zi; u]];
        else
            z = pde_var('out',1);
            PDE = [diff(p,'t')==diff(p,s1) - a*(p+q) + w;   diff(q,'t')==-diff(q,s1) - a*(p+q) + w;   z==zi];
        end
        if obs,     y = pde_var('sense',1);     PDE = [PDE; y==int(0.5*(p+q),s1,[0,1])];    end
        PDE = [PDE; subs(p,s1,1)==subs(q,s1,1);   subs(q,s1,0)==-subs(p,s1,0)];   % u(0) = 0 (u_t = 0: q(0) = -p(0)), u_s(1) = 0 (p(1) = q(1)); u = 0 at both ends would impose int u_s = 0, an integral constraint the converter refuses
        if a==1 && ~ctl,    ref = 0.371882;   refkind = 'Hinf norm (L2 input; modal peak; DN)';   end
    case 'wav1e'    % the damped 1-D wave of wav1 in energy coordinates: x1 = u_s, x2 = u_t (the energy is the L2 norm of the state); z = int (1-s) x1 = int u; variants obs (y = int x2), ctl (weighted u, z = [int u; u])
        a = 1;
        for k = 1:numel(params), if startsWith(params{k},'a='), a = str2double(params{k}(3:end-1)); end, end
        obs = any(strcmp(params,'obs=1;'));     ctl = any(strcmp(params,'ctl=1;'));
        x1 = pde_var(1,s1,[0,1],1);   x2 = pde_var(1,s1,[0,1],1);
        w = pde_var('in',1,s1,[0,1]);
        if ctl
            u = pde_var('control',1);   z = pde_var('out',2);
            PDE = [diff(x1,'t')==diff(x2,s1);   diff(x2,'t')==diff(x1,s1) - 2*a*x2 + w + s1*(1-s1)*u;   z==[int((1-s1)*x1,s1,[0,1]); u]];
        else
            z = pde_var('out',1);
            PDE = [diff(x1,'t')==diff(x2,s1);   diff(x2,'t')==diff(x1,s1) - 2*a*x2 + w;   z==int((1-s1)*x1,s1,[0,1])];
        end
        if obs,     y = pde_var('sense',1);     PDE = [PDE; y==int(x2,s1,[0,1])];    end
        PDE = [PDE; subs(x2,s1,0)==0;   subs(x2,s1,1)==0];
        if a==1 && ~ctl,    ref = 0.151199;   refkind = 'Hinf norm (L2 input; modal peak)';   end   % (wav1e)
    case {'wav1','wav2','wav3'}
        % The damped wave of the paper's Example 1 (arXiv 2603.17536) in 1, 2
        % or 3 variables: x1 = u in H2 with Dirichlet conditions, x2 = u_t in
        % L2, c = 1, a the damping (a00: undamped), w distributed, z = int x1;
        % variant h2: x2 in H2 with the conditions of x1 (the library's form)
        a = 1;
        for k = 1:numel(params), if startsWith(params{k},'a='), a = str2double(params{k}(3:end-1)); end, end
        h2 = any(strcmp(params,'h2=1;'));
        nd = str2double(plant(4));      sv = [s1;s2;s3];    s = sv(1:nd);   dom = repmat([0,1],nd,1);
        x1 = pde_var(1,s,dom);
        if h2,  x2 = pde_var(1,s,dom,2*ones(nd,1));   else,   x2 = pde_var(1,s,dom);   end
        w = pde_var('in',1,s,dom);   z = pde_var('out',1);
        lap = 0;    for k = 1:nd,   lap = lap + diff(x1,s(k),2);   end
        xb = x1;    if h2,  xb = [x1;x2];   end     % the states with conditions
        obs = any(strcmp(params,'obs=1;'));     ctl = any(strcmp(params,'ctl=1;'));
        if ctl      % a control through the weight prod s_k(1-s_k) (the dual LPI needs a weight), z = [int x1; u]
            u = pde_var('control',1);   z = pde_var('out',2);
            wt = 1;     for k = 1:nd,   wt = wt*(s(k)*(1-s(k)));   end
            if any(strcmp(vars,'wt')),  w = wt*pde_var('in',1);   end      % variant wt: w(t) through the weight too
            PDE = [diff(x1,'t')==x2;   diff(x2,'t')==lap - 2*a*x2 + w + wt*u;   z==[int(x1,s,dom); u]];
        else
            PDE = [diff(x1,'t')==x2;   diff(x2,'t')==lap - 2*a*x2 + w;   z==int(x1,s,dom)];
        end
        if obs,     y = pde_var('sense',1);     PDE = [PDE; y==int(x2,s,dom)];    end   % y = int u_t (12/01 07:43:31; was int x1 = z, a structural estimate)
        for k = 1:nd,   PDE = [PDE; subs(xb,s(k),0)==0;   subs(xb,s(k),1)==0];   end %#ok<AGROW>
        % H-infinity norm (L2 input, modal series over odd modes, 12/01): 1-D peak
        % 0.151199 at om 2.8055 (static gain 0.0912871); 2-D 0.0937489 at om 4.212
        % (static 0.0412615); 3-D 0.0684307 at 5.255
        rr = [0.151199 0.0937489 0.0684307];
        if a==1,    ref = rr(nd);   refkind = 'Hinf norm (L2 input; modal peak)';   end
    case 'ctrl'
        s = [s1;s2;s3];     dom = [0,1;0,1;0,1];
        x = pde_var(1,s,dom);   w = pde_var('in',1);   u = pde_var('control',1);
        y = pde_var('sense',1); z = pde_var('out',2);
        PDE = [diff(x,'t')==diff(x,s1,2)+diff(x,s2,2)+diff(x,s3,2)+pi^2*x+(s1*(1-s1)*s2*(1-s2)*s3*(1-s3))*w+u;
               z==[int(x,s,dom); u];    y==int(x,s,dom);
               subs(x,s1,0)==0; subs(x,s1,1)==0; subs(x,s2,0)==0; subs(x,s2,1)==0; subs(x,s3,0)==0; subs(x,s3,1)==0];
    otherwise,  error('study3d:plant','Unknown plant %s.',plant);
end
t0 = tic;   PIE = convert_PIETOOLS_PDE(PDE);    tconv = toc(t0);
e = min(PIE.dim,3);     % the settings entry of this dimension
% The settings: the tier, then the variants on the 3-D entry
st = lpisettings(tier);
for k = 1:numel(vars)
    v = vars{k};
    switch v
        case 'dD0',     st.lpi.ineq.dD = [st.lpi.ineq.dD(1:min(2,end)) 0];   st.lpi.ineq.dD = fitd(e,st.lpi.ineq.dD,0);
        case 'dD1',     st.lpi.ineq.dD = fitd(e,st.lpi.ineq.dD,1);
        case 'dD2',     st.lpi.ineq.dD = fitd(e,st.lpi.ineq.dD,2);
        case 'capm1',   st.sop.cap_delta = fitd(e,st.sop.cap_delta,-1);   % a cap below Jmax(T)
        case 'capm2',   st.sop.cap_delta = fitd(e,st.sop.cap_delta,-2);
        case 'cap0',    st.sop.cap_delta = fitd(e,st.sop.cap_delta,0);
        case 'cap1',    st.sop.cap_delta = fitd(e,st.sop.cap_delta,1);
        case 'cap3',    st.sop.cap_delta = fitd(e,st.sop.cap_delta,3);
        case 'cap4',    st.sop.cap_delta = fitd(e,st.sop.cap_delta,4);
        case 'cap2',    st.sop.cap_delta = fitd(e,st.sop.cap_delta,2);
        case 'capn',    st.sop.cap_delta = fitd(e,st.sop.cap_delta,NaN);
        case 'len1',    st.lpi.pos.len_com{e} = ones(1,e);    st.lpi.pos.len_sos{e}(2,:) = ones(1,e);
        case 'len3',    st.lpi.pos.len_com{e} = 3*ones(1,e);    st.lpi.pos.len_sos{e}(2,:) = 3*ones(1,e);
        case {'a1','a2','a3','a4'},   st.lpi.pos.len_sos{e}(1,:) = str2double(v(2))*ones(1,e);   % multiplier theta-length
        case {'b1','b3','b4'},        st.lpi.pos.len_com{e} = str2double(v(2))*ones(1,e);   st.lpi.pos.len_sos{e}(2,:) = str2double(v(2))*ones(1,e);
        case 's2dl',    st.settings_2d = settings_2d_stock('light');    % the stock 2-D storage and slack (2-D plants only)
        case 's2dh',    st.settings_2d = settings_2d_stock('heavy');
        case {'bt1','bt2','bt3'},     st.lpi.pos.len_sos{e}(2,:) = str2double(v(3))*ones(1,e);   % b theta-length only (s-length kept)
        case 'f1',      st.lpi.ineq.psatz{e} = 'faces1';
        case 'fnone',   st.lpi.ineq.psatz{e} = 'none';
        case 'f1lo',    st.lpi.ineq.psatz{e} = [0 2*(1:e)+1];   st.lpi.ineq.psatz_offset = [0 ones(1,e)];   % the lower faces one weight down
        case 'f1one',   st.lpi.ineq.psatz{e} = [0 3];           st.lpi.ineq.psatz_offset = [0 1];           % one face (direction 1, lower)
        case 'epn',     st.epneg = 1e-3;    % a decay term in the direct form (the tier's epneg is 0)
        case 'tree',    % no-op: marks rows run after the gain executive of the tree took the direct form (12/01 02:20)
        case 'yv',      % no-op: marks rows run with y = int u_t in the wave twins (since 12/01 07:43:31)
        case {'k36','k1','k2','k3'},   st.epneg = [3.6328 1 2 3]*(strcmp(v,{'k36','k1','k2','k3'})');   % decay rates 3.6328 (the paper's plate rate), 1, 2, 3
        case {'gf03','gf05','gf1','gf3','gf10'},   st.sop.gam_fixed = [0.3 0.5 1 3 10]*(strcmp(v,{'gf03','gf05','gf1','gf3','gf10'})');   % a fixed gain: the feasibility LPI at gamma 0.3, 0.5, 1, 3, 10
        case {'ep5','ep9','ep95','ep99','ep1','ep25','ep05','ep01','ep2','ep3','ep4'},   st.epneg = str2double(['0.' v(3:end)]);   % decay rates 0.<digits>
        case {'c1','c2'},   st.lpi.pos.len_inc{e} = str2double(v(2))*ones(1,e);   st.lpi.pos.len_sos{e}(3,:) = str2double(v(2))*ones(1,e);   % the incomplete integral c present
        case 'pall',    st.lpi.pos.patterns{e} = 'all';
        case 'psep',    st.lpi.pos.patterns{e} = 'separable';
        case 'punif',   st.lpi.pos.patterns{e} = 'uniform';
        case 'pab',     st.lpi.pos.patterns{e} = {'aaa','bbb'};
        case 'fa',      st.lpi.ineq.psatz{e} = 'auto';
        case 'dwf0',    st.sop.dw_feas = fitd(e,st.sop.dw_feas,0);
        case 'dwf1',    st.sop.dw_feas = fitd(e,st.sop.dw_feas,1);
        case 'dwf2',    st.sop.dw_feas = fitd(e,st.sop.dw_feas,2);
        case 'dwP0',    st.sop.dw_P = fitd(e,st.sop.dw_P,0);
        case 'dwP1',    st.sop.dw_P = fitd(e,st.sop.dw_P,1);
        case 'dwP2',    st.sop.dw_P = fitd(e,st.sop.dw_P,2);
        case 'r1',      st.sop.max_raise_feas = fitd(e,st.sop.max_raise_feas,1);  st.sop.max_raise = fitd(e,st.sop.max_raise,1);
        case 'r2',      st.sop.max_raise_feas = fitd(e,st.sop.max_raise_feas,2);  st.sop.max_raise = fitd(e,st.sop.max_raise,2);
        case 'wmin2',   st.lpi.ineq.wmin = fitd(e,st.lpi.ineq.wmin,2);
        case 'degQ2',   st.sop.deg_Q{e} = [2 2 2];  % the 1x3 degree [mult out in] of the free operator
        case 'degQ011', st.sop.deg_Q{e} = [0 1 1];  % the 2-D wave example's Q degrees
        case 'degQ0',   st.sop.deg_Q{e} = [0 0 0];  % Q with constant kernels
        case 'degQ100', st.sop.deg_Q{e} = [1 0 0];
        otherwise
            if ~(startsWith(v,'lam') || strcmp(v,'mix') || strcmp(v,'dir') || strcmp(v,'h2') || strcmp(v,'obs') || strcmp(v,'ctl') || strcmp(v,'wt') || (startsWith(v,'sg') && all(isstrprop(v(3:end),'digit'))) || (startsWith(v,'a') && numel(v)>2)),   error('study3d:variant','Unknown variant %s.',v);   end
    end
end
st.sop.verbose = true;
% The executive
val = NaN;  status = 'none';   cert = false;   nx = NaN;  m = NaN;  dw = NaN;   note = '';
t0 = tic;
try
    switch ex
        case 'stabP',   [~,~,info] = PIETOOLS_stability(PIE,st,'P');
        case 'stabQ',   [~,~,info] = PIETOOLS_stability(PIE,st,'Q');
        case 'stabQd',  [~,~,info] = PIETOOLS_stability(PIE,st,'Qd');   % the dual direct form (the 'Q' form on T', A' in two or more variables)
        case 'hinfP',   [~,~,val,info] = PIETOOLS_Hinf_gain(PIE,st,'P');
        case 'hinfQ',   [~,~,val,info] = PIETOOLS_Hinf_gain(PIE,st,'Q');
        case 'hinfDQ',  [~,~,val,info] = PIETOOLS_Hinf_gain_dq(PIE,st,'Q');   % the direct-form candidate (side copy in this folder)
        case 'hest',    [~,L,val,~,~,info] = PIETOOLS_Hinf_estimator(PIE,st);   note = ['L ' class(L)];
        case 'hestDQ',  [~,L,val,~,~,info] = PIETOOLS_Hinf_estimator_dq(PIE,st);   note = ['L ' class(L)];   % the direct-form estimator prototype (side copy)
        case 'hctrl',   [~,K,val,~,~,info] = PIETOOLS_Hinf_control(PIE,st);     note = ['K ' class(K)];
        case 'hctrlDQ', [~,K,val,~,~,info] = PIETOOLS_Hinf_control_dq(PIE,st);  note = ['K ' class(K)];   % the direct dual control prototype (side copy)
        case 'h2n',     [~,~,val,~,~,info] = PIETOOLS_H2_norm(PIE,st);
        case 'hinfQd',  [~,~,val,info] = PIETOOLS_Hinf_gain(PIE,st,'Qd');   % the dual gain form (storage R, T*Q = R)
        case 'h2nc',    [~,~,val,~,~,info] = PIETOOLS_H2_norm(PIE,st,'c');   % the dual H2 form
        case 'h2nold',  [~,~,val,~,~,info] = PIETOOLS_H2_norm_old(PIE,st);       % the H2 form 'o' before 12/01 (storage R, T'Q = R; side copy)
        case 'h2ncold', [~,~,val,~,~,info] = PIETOOLS_H2_norm_old(PIE,st,'c');   % the H2 form 'c' before 12/01 (side copy)
        case 'h2ndw',   [~,~,val,~,~,info] = PIETOOLS_H2_norm_dw(PIE,st);        % the direct 'o' with the base raise dw_Q kept (side copy)
        case 'h2ncdw',  [~,~,val,~,~,info] = PIETOOLS_H2_norm_dw(PIE,st,'c');    % the direct 'c' with the base raise dw_Q kept (side copy)
        case 'hinfQdold', [~,~,val,info] = PIETOOLS_Hinf_gain_qdold(PIE,st,'Qd'); % the dual gain form before 12/01 (side copy)
        case 'wp',      [~,~,~,val,info] = PIETOOLS_well_posedness(PIE,st);
        otherwise,      error('study3d:exec','Unknown executive %s.',ex);
    end
    status = info.status;   cert = info.certified;
    if isfield(info,'shape') && isstruct(info.shape)
        if isfield(info.shape,'nx'),    nx = info.shape.nx;     end
        if isfield(info.shape,'m'),     m = info.shape.m;       end
    end
    if isfield(info,'dw'),  dw = info.dw;   end
catch ME
    status = 'ERR';     note = strrep(ME.message,',',';');
    fprintf('%s\n',getReport(ME,'basic','hyperlinks','off'));
end
tsolve = toc(t0);
gap = NaN;  if ~isnan(ref) && ~isnan(val),  gap = val/ref - 1;   end
row = sprintf('%s,%s,%s,%s,%s,%s,%d,%.8g,%.8g,%s,%.3g,%d,%d,%.1f,%.1f,%g,%s\n', ...
      datestr(now,'yyyy-mm-dd HH:MM'),label,plant,ex,tier,status,cert,val,ref,refkind,gap,nx,m,tconv,tsolve,dw,note);
f = fullfile(here,'results.csv');
if ~exist(f,'file')
    fid = fopen(f,'w');
    fprintf(fid,'time,label,plant,exec,tier,status,certified,value,reference,refkind,relgap,nx,m,convert_s,exec_s,dw_last,note\n');
    fclose(fid);
end
fid = fopen(f,'a');     fprintf(fid,'%s',row);    fclose(fid);
fprintf('ROW %s',row);
fprintf('--- done (%s)\n',datestr(now,'yyyy-mm-dd HH:MM:SS'));
diary off
end

function v = fitd(e,v,x)
% V = FITD(E,V,X) the per-dimension vector V with its entry E set to X
% (a scalar V is spread to three entries first).
if isscalar(v),     v = [v v v];    end
if numel(v)<3,      v = [v repmat(v(end),1,3-numel(v))];    end
v(e) = x;
end

function g = trgain(n,lam)
% G = TRGAIN(N,LAM) the L2 gain of the transport equation with reaction
% lam in N variables, zero inflow, distributed L2 input w and output
% z = int x: the static gain of a positive system, the L2 norm of
% g(eta) = (exp(lam (1 - max eta)) - 1)/lam, max of N uniforms with
% density N v^(N-1) (lam = 0: g = 1 - max eta).
if lam==0,  f = @(v) n*v.^(n-1).*(1-v).^2;
else,       f = @(v) n*v.^(n-1).*((exp(lam*(1-v))-1)/lam).^2;  end
g = sqrt(integral(f,0,1));
end
