function plate_study(label)
% PLATE_STUDY(LABEL) runs one case of the 2-D Kirchhoff plate trials and
% appends a row to results.csv in this folder (diary <LABEL>_diary.log).
% LABEL = '<plant>_<exec>_<tier>[_<variants>]':
%   plant   hL2   hinged plate with viscous damping, x1 = deflection in
%                 H^(4,4), x2 = velocity in L2, w in L2 distributed, z = int x1;
%           hH4   the same with x2 in H^(4,4) under the hinged conditions;
%           hobs  hL2 plus the sensed output y = int x1 (estimator plant);
%           hctl  hinged plate, finite-dimensional w(t) and u(t) through the
%                 weight s1(1-s1)s2(1-s2), z = [int x1; u], y = int x1
%                 (controller plant); variant vH4: x2 in H^(4,4);
%           cl    the library's clamped plate with structural damping
%                 (PIETOOLS_PDE_Ex_2D_Plate_Eq, its st);
%           mv    the hinged plate in the moment-velocity form, v = Lap x1
%                 and x2 = x1_t, both in H^(2,2) with Dirichlet conditions:
%                 v_t = Lap x2, x2_t = -Lap v - 2a x2 + w, z = int v;
%           mvobs mv plus y = int v + w2 (estimator plant);
%           mvctl mv with w(t), u(t) through s1(1-s1)s2(1-s2), z = [int v; u];
%   exec    stabQ, stabP (PIETOOLS_stability 'Q', 'P'), hinfQ, hinfP
%           (PIETOOLS_Hinf_gain), hest (PIETOOLS_Hinf_estimator), hctrl
%           (PIETOOLS_Hinf_control);
%   tier    light, stripped, heavy, custom; 'file' = the st of the library file (cl);
%   variants joined by '+': dD0, dD1 (lpi.ineq.dD), degQ011, degQ1, degQ2,
%           degQ022 (sop.deg_Q{2}), fnone, f1, fa (lpi.ineq.psatz{2}), epnegX
%           (st.epneg = X), aX (damping a = X), alpX (alp0 = X, cl),
%           capX (sop.cap_delta(2) = X), eppos0 (st.eppos = 0), vH4.
here = fileparts(mfilename('fullpath'));
diary(fullfile(here,[label '_diary.log']));
root = 'C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS';
if isempty(which('poslpivar')),  run(fullfile(root,'pietools_path_update.m'));  end
fprintf('--- %s (%s)\n',label,char(datetime('now')));
parts = strsplit(label,'_');
plant = parts{1};   ex = parts{2};   tier = parts{3};
vars = {};  if numel(parts)>=4,     vars = strsplit(strjoin(parts(4:end),'_'),'+');     end
a = 1;  alp0 = 0.2;  vH4 = any(strcmp(vars,'vH4'));
bs = 1 + 15*any(strcmp(vars,'b16'));      % b16: the weight b scaled to max 1
for k = 1:numel(vars)
    v = vars{k};
    if ~isempty(regexp(v,'^a[\d.]+$','once')),    a = str2double(v(2:end));     end
    if startsWith(v,'alp'),      alp0 = str2double(v(4:end));  end
end
% The plant and its reference (modal series, plate_refs.m)
pvar s1 s2
clear stateNameGenerator
s = [s1;s2];    dom = [0,1;0,1];
ref = NaN;  refkind = '';
switch plant
    case 'cl'
        [PDE,stf] = PIETOOLS_PDE_Ex_2D_Plate_Eq(0,{sprintf('alp0=%g;',alp0)});
        refkind = 'none (paper: rate >= 3.6328 at alp0 = 0.2)';
    case {'mv','mvobs','mvctl','mvw','mvobs2','mvv','mvvobs','mvvctl','mvvobsb'}
        v = pde_var(s,dom,[2;2]);   x2 = pde_var(s,dom,[2;2]);
        lapv = diff(v,s1,2) + diff(v,s2,2);     lapx2 = diff(x2,s1,2) + diff(x2,s2,2);
        % modal reference: modes sin sin, mu_k = pi^2 (k1^2 + k2^2), lam_k = mu_k^2,
        % v_k = -mu_k q_k; phat_k = int of the normalized mode, bhat_k its weight integral
        ks = 1:2:39;    [K1,K2] = ndgrid(ks,ks);
        mu = pi^2*(K1.^2+K2.^2);    lam = mu.^2;
        phat = 2*(2./(K1*pi)).*(2./(K2*pi));    bhat = bs*2*(4./(K1*pi).^3).*(4./(K2*pi).^3);
        om = [0, logspace(-1,4,40001)];
        switch plant
            case 'mv'
                w = pde_var('in',1,s,dom);  z = pde_var('out',1);
                PDE = [diff(v,'t')==lapx2;  diff(x2,'t')==-lapv - 2*a*x2 + w;  z==int(v,s,dom)];
                g = @(o) sqrt(sum(phat(:).^2.*mu(:).^2./abs(lam(:)-o^2+2i*a*o).^2));
                refkind = 'Hinf norm w in L2 -> int v (modal peak)';
            case 'mvobs'
                w = pde_var('in',1,s,dom);  w2 = pde_var('in',1);  z = pde_var('out',1);  y = pde_var('sense',1);
                if any(strcmp(vars,'nonoise'))      % y = int v, no noise (D21 = 0)
                    PDE = [diff(v,'t')==lapx2;  diff(x2,'t')==-lapv - 2*a*x2 + w;  z==int(v,s,dom);  y==int(v,s,dom)];
                else
                    PDE = [diff(v,'t')==lapx2;  diff(x2,'t')==-lapv - 2*a*x2 + w;  z==int(v,s,dom);  y==int(v,s,dom)+w2];
                end
                g = @(o) sqrt(sum(phat(:).^2.*mu(:).^2./abs(lam(:)-o^2+2i*a*o).^2));
                refkind = 'open-loop Hinf norm w in L2 -> int v (modal peak)';
            case 'mvw'      % the gain plant of example 77: w(t) through the weight b
                w = pde_var('in',1);   z = pde_var('out',1);
                b = bs*s1*(1-s1)*s2*(1-s2);
                PDE = [diff(v,'t')==lapx2;  diff(x2,'t')==-lapv - 2*a*x2 + b*w;  z==int(v,s,dom)];
                g = @(o) abs(sum(phat(:).*bhat(:).*(-mu(:))./(lam(:)-o^2+2i*a*o)));
                refkind = 'Hinf norm w(t) weighted -> int v (modal peak)';
            case 'mvobs2'   % estimator plant: w(t) through b, y = int x2 (velocity), z = int v
                w = pde_var('in',1);   z = pde_var('out',1);   y = pde_var('sense',1);
                b = bs*s1*(1-s1)*s2*(1-s2);
                if any(strcmp(vars,'noise'))
                    w2 = pde_var('in',1);
                    PDE = [diff(v,'t')==lapx2;  diff(x2,'t')==-lapv - 2*a*x2 + b*w;  z==int(v,s,dom);  y==int(x2,s,dom)+w2];
                else
                    PDE = [diff(v,'t')==lapx2;  diff(x2,'t')==-lapv - 2*a*x2 + b*w;  z==int(v,s,dom);  y==int(x2,s,dom)];
                end
                g = @(o) abs(sum(phat(:).*bhat(:).*(-mu(:))./(lam(:)-o^2+2i*a*o)));
                refkind = 'open-loop Hinf norm w(t) weighted -> int v (modal peak); estimator lower bound = static gain';
            case {'mvv','mvvobs','mvvctl','mvvobsb'}   % velocity output z = int x2; w(t) (and u(t)) through b
                w = pde_var('in',1);   b = bs*s1*(1-s1)*s2*(1-s2);
                switch plant
                    case 'mvv'
                        z = pde_var('out',1);
                        PDE = [diff(v,'t')==lapx2;  diff(x2,'t')==-lapv - 2*a*x2 + b*w;  z==int(x2,s,dom)];
                    case 'mvvobs'   % y = int v, the mean moment (no noise)
                        z = pde_var('out',1);   y = pde_var('sense',1);
                        PDE = [diff(v,'t')==lapx2;  diff(x2,'t')==-lapv - 2*a*x2 + b*w;  z==int(x2,s,dom);  y==int(v,s,dom)];
                    case 'mvvobsb'  % y = int 36*b*x2, the b-weighted mean velocity (no noise)
                        z = pde_var('out',1);   y = pde_var('sense',1);
                        PDE = [diff(v,'t')==lapx2;  diff(x2,'t')==-lapv - 2*a*x2 + b*w;  z==int(x2,s,dom);  y==int(36*s1*(1-s1)*s2*(1-s2)*x2,s,dom)];
                    case 'mvvctl'
                        u = pde_var('control',1);   z = pde_var('out',2);
                        PDE = [diff(v,'t')==lapx2;  diff(x2,'t')==-lapv - 2*a*x2 + b*w + b*u;  z==[int(x2,s,dom); u]];
                end
                g = @(o) abs(sum(phat(:).*bhat(:).*(1i*o)./(lam(:)-o^2+2i*a*o)));
                refkind = 'open-loop Hinf norm w(t) weighted -> int x2 (modal peak)';
            case 'mvctl'
                w = pde_var('in',1);   u = pde_var('control',1);   z = pde_var('out',2);
                b = bs*s1*(1-s1)*s2*(1-s2);
                PDE = [diff(v,'t')==lapx2;  diff(x2,'t')==-lapv - 2*a*x2 + b*w + b*u;  z==[int(v,s,dom); u]];
                g = @(o) abs(sum(phat(:).*bhat(:).*(-mu(:))./(lam(:)-o^2+2i*a*o)));
                refkind = 'open-loop Hinf norm w(t) weighted -> int v (modal peak)';
        end
        gv = arrayfun(g,om);    [~,ig] = max(gv);
        omf = linspace(om(max(ig-1,1)),om(min(ig+1,end)),20001);
        [ref,j] = max(arrayfun(g,omf));
        fprintf('reference %.8g at om = %.6g (static %.8g)\n',ref,omf(j),gv(1));
        PDE = [PDE;
               subs([v;x2],s1,0)==0;   subs([v;x2],s1,1)==0;
               subs([v;x2],s2,0)==0;   subs([v;x2],s2,1)==0];
    otherwise
        x1 = pde_var(s,dom,[4;4]);
        if strcmp(plant,'hH4') || vH4,  x2 = pde_var(s,dom,[4;4]);  else,  x2 = pde_var(s,dom);  end
        lap2 = diff(x1,s1,4) + 2*diff(x1,[s1;s2],[2;2]) + diff(x1,s2,4);
        z = pde_var('out',1);
        switch plant
            case {'hL2','hH4'}
                w = pde_var('in',1,s,dom);
                PDE = [diff(x1,'t')==x2;  diff(x2,'t')==-lap2 - 2*a*x2 + w;  z==int(x1,s,dom)];
                refs = [0.5 0.0410771; 1 0.0205584; 2 0.0103192; 5 0.00424503; 10 0.00238175; 20 0.0020807];
                refkind = 'Hinf norm (w in L2; modal peak)';
            case 'hobs'
                w = pde_var('in',1,s,dom);     y = pde_var('sense',1);
                PDE = [diff(x1,'t')==x2;  diff(x2,'t')==-lap2 - 2*a*x2 + w;  z==int(x1,s,dom);  y==int(x1,s,dom)];
                refs = [0.5 0.0410771; 1 0.0205584; 2 0.0103192; 5 0.00424503; 10 0.00238175; 20 0.0020807];
                refkind = 'open-loop Hinf norm (w in L2; modal peak)';
            case 'hctl'
                w = pde_var('in',1);   u = pde_var('control',1);   y = pde_var('sense',1);   z = pde_var('out',2);
                b = s1*(1-s1)*s2*(1-s2);
                PDE = [diff(x1,'t')==x2;  diff(x2,'t')==-lap2 - 2*a*x2 + b*w + b*u;  z==[int(x1,s,dom); u];  y==int(x1,s,dom)];
                refs = [0.5 0.00136726; 1 0.000684293; 2 0.000343481; 5 0.00014131; 10 7.93091e-05; 20 6.93138e-05];
                refkind = 'open-loop Hinf norm (weighted w(t); modal peak)';
        end
        i = find(refs(:,1)==a,1);   if ~isempty(i),  ref = refs(i,2);  end
        % hinged: x1 = 0 and x1_{s_j s_j} = 0 on every edge (x2 too when in H^(4,4))
        xb = x1;    if strcmp(plant,'hH4') || vH4,  xb = [x1;x2];  end
        PDE = [PDE;
               subs(xb,s1,0)==0;   subs(diff(xb,s1,2),s1,0)==0;   subs(xb,s1,1)==0;   subs(diff(xb,s1,2),s1,1)==0;
               subs(xb,s2,0)==0;   subs(diff(xb,s2,2),s2,0)==0;   subs(xb,s2,1)==0;   subs(diff(xb,s2,2),s2,1)==0];
end
t0 = tic;   PIE = convert_PIETOOLS_PDE(PDE);    tconv = toc(t0);
fprintf('converted in %.1f s: dim %s, T %s\n',tconv,mat2str(PIE.dim),mat2str(size(PIE.T)));
% the feedthrough terms of the synthesis plants
for f = {'D11','D12','D21'}
    if isfield(PIE,f{1}) || isprop(PIE,f{1})
        try,  fprintf('%s:\n',f{1});  disp(PIE.(f{1}));  catch,  end
    end
end
% Settings
if strcmp(tier,'file'),   st = stf;   else,   st = lpisettings(tier);   end
for k = 1:numel(vars)
    v = vars{k};
    switch v
        case 'dD0',       st.lpi.ineq.dD = 0;
        case 'dD1',       st.lpi.ineq.dD = 1;
        case 'degQ011',   st.sop.deg_Q{2} = [0 1 1];
        case 'degQ1',     st.sop.deg_Q{2} = 1;
        case 'degQ2',     st.sop.deg_Q{2} = 2;
        case 'degQ022',   st.sop.deg_Q{2} = [0 2 2];
        case 'fnone',     st.lpi.ineq.psatz{2} = 'none';
        case 'f1',        st.lpi.ineq.psatz{2} = 'faces1';
        case 'fa',        st.lpi.ineq.psatz{2} = 'auto';
        case 'eppos0',    st.eppos = 0;
        case 'mr0',       st.sop.max_raise(2) = 0;
        otherwise
            if startsWith(v,'epneg'),  st.epneg = str2double(v(6:end));  end
            if startsWith(v,'cap'),    st.sop.cap_delta(2) = str2double(v(4:end));  end
            if startsWith(v,'eppos'),  st.eppos = str2double(v(6:end));  end
    end
end
% The executive
status = '';  val = NaN;  ndv = NaN;  m = NaN;  note = '';
t1 = tic;
try
    switch ex
        case 'stabQ',   [prog,~,info] = PIETOOLS_stability(PIE,st,'Q');
        case 'stabP',   [prog,~,info] = PIETOOLS_stability(PIE,st,'P');
        case 'hinfQ',   [prog,~,val,info] = PIETOOLS_Hinf_gain(PIE,st,'Q');
        case 'hinfP',   [prog,~,val,info] = PIETOOLS_Hinf_gain(PIE,st,'P');
        case 'hinfPd',  [prog,~,val,info] = PIETOOLS_Hinf_gain(PIE,st,'Pd');
        case 'stabPd',  [prog,~,info] = PIETOOLS_stability(PIE,st,'Pd');
        case 'hest',    [prog,L,val,~,~,info] = PIETOOLS_Hinf_estimator(PIE,st);
                        if ~isempty(L),  note = sprintf('L extracted, dim %s',mat2str(L.dim));  end
        case 'hctrl',   [prog,K,val,~,~,info] = PIETOOLS_Hinf_control(PIE,st);
                        if ~isempty(K),  note = sprintf('K extracted, dim %s',mat2str(K.dim));  end
    end
    status = info.status;
    if isfield(prog,'decvartable'),  ndv = numel(prog.decvartable);  end
    if isfield(prog,'solinfo') && isfield(prog.solinfo,'y'),  m = numel(prog.solinfo.y);  end
    if isfield(info,'hist'),  note = [note ' raises ' mat2str(numel(info.hist)-1)];  end
catch ME
    status = 'error';   note = strrep(ME.message,newline,' ');
end
tsol = toc(t1);
gap = NaN;  if ~isnan(ref) && ~isnan(val),  gap = 100*(val/ref-1);  end
fid = fopen(fullfile(here,'results.csv'),'a');
fprintf(fid,'%s,%s,%s,%.8g,%.8g,%.2f,%.0f,%.0f,%.1f,%.1f,%s,"%s"\n',char(datetime('now','Format','yyyy-MM-dd HH:mm')),label,status,val,ref,gap,ndv,m,tconv,tsol,refkind,strrep(note,'"',''''));
fclose(fid);
fprintf('ROW %s: %s value %.8g (ref %.8g, gap %.2f %%), ndv %.0f, m %.0f, conv %.1f s, solve %.1f s; %s\n',label,status,val,ref,gap,ndv,m,tconv,tsol,note);
diary off
end
