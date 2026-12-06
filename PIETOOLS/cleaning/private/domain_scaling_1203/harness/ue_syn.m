function ue_syn(H,tag,as)
% UE_SYN(H,TAG,AS) the synthesis, H2, well-posedness and other stability
% forms of the tree H on the heat equation on [a, a+1], a in AS,
%   u_t = u_ss + lam u + w + v,  u(a) = u(a+1) = 0,  lam = pi^2/2,
%   z = [int u ds; v],  y = int (s - a) u ds,
% (w disturbance, v control, z regulated, y sensed): the same system for
% every a, so every bound is independent of a. Each synthesized gain is
% checked on the PIE on its own domain: the closed loop (CLOSEDLOOPPIE
% 'controller', 'dynamic') or the error system T e_t = (A + L C2) e +
% (B1 + L D21) w, z = C1 e of the observer, by PIETOOLS_Hinf_gain 'Q' or
% PIETOOLS_H2_norm 'c' of the same tree. Saved to results/ue_<TAG>.mat
% (field out) for UE_COMPARE; one line per run.
% MMP, 12/03/2026.
ds_setup(H);
w = which('exec_unitbox','-all');
fprintf('## ue_syn %s: exec_unitbox %s\n',tag,strjoin(w,' | '));
out = struct('a',{},'name',{},'status',{},'certified',{},'eta',{},'gam',{},'X',{},'check',{},'t',{});
for a = as
    PIE = sys(a);
    stOF = lpisettings('light');    stOF.eppos = 1e-7;  stOF.eppos2 = 1e-7;     % as advised in its help
    runs = {'Hinf_control',     @() PIETOOLS_Hinf_control(PIE,[],'P'),          'K','ctrl_inf';
            'Hinf_estimator',   @() PIETOOLS_Hinf_estimator(PIE,[],[],'P'),     'L','est_inf';
            'H2_norm c',        @() PIETOOLS_H2_norm(PIE,[],'c'),               'W','none';
            'H2_control',       @() PIETOOLS_H2_control(PIE,[]),                'K','ctrl_h2';
            'H2_estimator',     @() PIETOOLS_H2_estimator(PIE,[]),              'L','est_h2';
            'Hinf_OFcontrol',   @() PIETOOLS_Hinf_OFcontrol(PIE,stOF),          'Kc','dyn';
            'well_posedness',   @() PIETOOLS_well_posedness(PIE,[]),            'P','none';
            'stability Q',      @() PIETOOLS_stability(PIE,[],'Q'),             'P','none';
            'stability Pd',     @() PIETOOLS_stability(PIE,[],'Pd'),            'P','none'};
    for r = 1:size(runs,1)
        [name,fh,~,chk] = runs{r,:};
        o = struct('a',a,'name',name,'status','error','certified',NaN,'eta',NaN,'gam',NaN,'X',[],'check',NaN,'t',NaN);
        t0 = tic;
        try
            [o.gam,o.X,info] = call(name,fh);
            o.status = info.status;     o.certified = info.certified;   o.eta = info.hist(end).eta;
            o.t = toc(t0);
            % The gain on the PIE on its own domain
            if o.certified && ~isempty(o.X)
                switch chk
                    case 'ctrl_inf',    [~,~,o.check] = PIETOOLS_Hinf_gain(closedLoopPIE(PIE,o.X),[],'Q');
                    case 'ctrl_h2',     [~,~,o.check] = PIETOOLS_H2_norm(closedLoopPIE(PIE,o.X),[],'c');
                    case 'est_inf',     [~,~,o.check] = PIETOOLS_Hinf_gain(errsys(PIE,o.X),[],'Q');
                    case 'est_h2',      [~,~,o.check] = PIETOOLS_H2_norm(errsys(PIE,o.X),[],'c');
                    case 'dyn',         [~,~,o.check] = PIETOOLS_Hinf_gain(closedLoopPIE(PIE,o.X,'dynamic'),[],'Q');
                end
            end
        catch ME
            o.t = toc(t0);  o.status = ['error: ',ME.message];
        end
        out(end+1) = o; %#ok<AGROW>
        fprintf('  [%s] a = %g %-15s %s cert %d eta %.1e gam %.8g check %.8g, %.1f s\n', ...
                tag,a,name,o.status,o.certified,o.eta,o.gam,o.check,o.t);
    end
end
save(fullfile(fileparts(mfilename('fullpath')),'..','results',['ue_',tag,'.mat']),'out');
fprintf('## ue_syn %s done %s, peak %.2f GB\n',tag,char(datetime('now')),ds_peak());
end

function [gam,X,info] = call(name,fh)
% the bound, the main operator and the info of one executive call
gam = NaN;
switch name
    case {'Hinf_control','Hinf_estimator'},     [~,X,gam,~,~,info] = fh();
    case 'H2_norm c',                           [~,X,gam,~,~,info] = fh();
    case {'H2_control','H2_estimator'},         [~,X,gam,~,~,~,info] = fh();
    case 'Hinf_OFcontrol',                      [~,X,gam,info] = fh();
    case 'well_posedness',                      [~,X,~,~,info] = fh();
    otherwise,                                  [~,X,info] = fh();
end
end

function PIE = sys(a)
% the PIE of the heat equation on [a, a+1] of the header
pvar t s
d = [a a+1];    lam = pi^2/2;
u = pde_var('state',1,s,d);
w = pde_var('in',1);    v = pde_var('control',1);
z = pde_var('out',2);   y = pde_var('sense',1);
PDE = [diff(u,t)==diff(u,s,2)+lam*u+w+v;
       z==[int(u,s,d); v];
       y==int((s-a)*u,s,d);
       subs(u,s,d(1))==0; subs(u,s,d(2))==0];
evalc('PIE = convert(PDE,''pie'');');
end

function E = errsys(PIE,L)
% the error system of the observer gain L: T e_t = (A + L C2) e + (B1 + L
% D21) w, z = C1 e + D11 w
E = piess(PIE.T,PIE.A + L*PIE.C2,PIE.B1 + L*PIE.D21,PIE.C1,PIE.D11);
end
