function ue_syn2(H,tag,as)
% UE_SYN2(H,TAG,AS) the synthesis executives of the tree H on the plants of
% the library examples, moved to [a, a+1], a in AS (the same systems for
% every a), with the settings st of those examples:
%   C  PIETOOLS_PDE_Ex_Reaction_Diffusion_Eq_with_Controlled_Input:
%      x_t = x_ss + 10 x + b (u + w), b = (s-a)(1-(s-a)), x(a) = x(a+1) = 0,
%      z = [int x ds; u], and y = x_s(a+1) for the output feedback;
%   O  PIETOOLS_PDE_Ex_Heat_Eq_with_Observed_Output:
%      x_t = x_ss + w, x(a) = x(a+1) = 0, z = int x ds + w, y = x_s(a+1)
%      (gain bound 1.0045 in its help).
% Runs: Hinf_control, H2_control and Hinf_OFcontrol (eppos 1e-7, as its help
% advises) on C; Hinf_estimator and Hinf_gain on O; H2_estimator on C.
% Each synthesized gain is checked twice by PIETOOLS_Hinf_gain 'Q' or
% PIETOOLS_H2_norm 'c' of the same tree: on the closed loop (or the error
% system) of the PIE on [a, a+1] (check), and, when the executive mapped
% its output back (info.unitbox), on the unit box: the PIE of the LPI and
% the output mapped to [0,1] again (check_u, RESCALE_DOM). Saved to
% results/ue_<TAG>.mat (field out); one line per run.
% MMP, 12/03/2026.
ds_setup(H);
fprintf('## ue_syn2 %s: exec_unitbox %s\n',tag,strjoin(which('exec_unitbox','-all'),' | '));
stC = lpisettings('stripped');  stC.lpi.pos.len_com{1} = 0;     stC.lpi.pos.len_sos{1} = [0;2;2];
stC.lpi.ineq.cap_inc = 'auto';  stC.lpi.var.deg{1} = [0 2 2];
stO = lpisettings('light');     stO.lpi.pos.len_sos{1} = [2;1;1];   stO.lpi.ineq.dD = 0;
stO.lpi.var.deg{1} = [1 2 2];   stO.sop.dw_P = [0 2 1];
stOF = lpisettings('light');    stOF.eppos = 1e-7;  stOF.eppos2 = 1e-7;
out = struct('a',{},'name',{},'status',{},'certified',{},'eta',{},'gam',{},'X',{},'check',{},'check_u',{},'t',{});
for a = as
    C = plant('C',a);   O = plant('O',a);
    runs = {'Hinf_control C',   C, @(P) PIETOOLS_Hinf_control(P,stC,'P'),       'ctrl_inf';
            'H2_control C',     C, @(P) PIETOOLS_H2_control(P,stC),             'ctrl_h2';
            'Hinf_OFcontrol C', C, @(P) PIETOOLS_Hinf_OFcontrol(P,stOF),        'dyn';
            'Hinf_estimator O', O, @(P) PIETOOLS_Hinf_estimator(P,stO,[],'P'),  'est_inf';
            'Hinf_gain O',      O, @(P) PIETOOLS_Hinf_gain(P,stO,'Q'),          'none';
            'H2_estimator C',   C, @(P) PIETOOLS_H2_estimator(P,stC),           'est_h2'};
    for r = 1:size(runs,1)
        [name,PIE,fh,chk] = runs{r,:};
        o = struct('a',a,'name',name,'status','error','certified',NaN,'eta',NaN,'gam',NaN,'X',[], ...
                   'check',NaN,'check_u',NaN,'t',NaN);
        t0 = tic;
        try
            [o.gam,o.X,info] = call(name,fh,PIE);
            o.status = info.status;     o.certified = info.certified;   o.eta = info.hist(end).eta;
            o.t = toc(t0);
            if o.certified && ~isempty(o.X) && ~strcmp(chk,'none')
                o.check = check(chk,PIE,o.X);
                if isfield(info,'unitbox') && ~isempty(info.unitbox)
                    o.check_u = check(chk,info.unitbox.PIE,tounit(o.X,info.unitbox.PIE.dom));
                end
            end
        catch ME
            o.t = toc(t0);  o.status = ['error: ',ME.message];
        end
        out(end+1) = o; %#ok<AGROW>
        fprintf('  [%s] a = %g %-17s %s cert %d eta %.1e gam %.8g check %.8g check_u %.8g, %.1f s\n', ...
                tag,a,name,o.status,o.certified,o.eta,o.gam,o.check,o.check_u,o.t);
    end
end
save(fullfile(fileparts(mfilename('fullpath')),'..','results',['ue_',tag,'.mat']),'out');
fprintf('## ue_syn2 %s done %s, peak %.2f GB\n',tag,char(datetime('now')),ds_peak());
end

function g = check(chk,PIE,X)
% the closed-loop (or error-system) bound of the gain X with the PIE
switch chk
    case 'ctrl_inf',    [~,~,g] = PIETOOLS_Hinf_gain(closedLoopPIE(PIE,X),[],'Q');
    case 'ctrl_h2',     [~,~,g] = PIETOOLS_H2_norm(closedLoopPIE(PIE,X),[],'c');
    case 'dyn',         [~,~,g] = PIETOOLS_Hinf_gain(closedLoopPIE(PIE,X,'dynamic'),[],'Q');
    case 'est_inf',     [~,~,g] = PIETOOLS_Hinf_gain(errsys(PIE,X),[],'Q');
    case 'est_h2',      [~,~,g] = PIETOOLS_H2_norm(errsys(PIE,X),[],'c');
end
end

function X = tounit(X,unit)
% an 'opvar' object (or a struct of them) mapped to the unit box again
if isa(X,'opvar')
    if ~isempty(X.vars),    X = ds_pos('rescale_dom',X,repmat(unit(1,:),numel(X.vars),1));    end
elseif isstruct(X)
    for f = fieldnames(X)',     X.(f{1}) = tounit(X.(f{1}),unit);   end
end
end

function [gam,X,info] = call(name,fh,PIE)
% the bound, the main operator and the info of one executive call
switch strtok(name)
    case 'Hinf_control',                    [~,X,gam,~,~,info] = fh(PIE);
    case {'H2_control','H2_estimator'},     [~,X,gam,~,~,~,info] = fh(PIE);
    case 'Hinf_OFcontrol',                  [~,X,gam,info] = fh(PIE);
    case 'Hinf_estimator',                  [~,X,gam,~,~,info] = fh(PIE);
    case 'Hinf_gain',                       [~,X,gam,info] = fh(PIE);
end
end

function PIE = plant(kind,a)
% the PIE of plant C or O of the header on [a, a+1]
pvar t s
d = [a a+1];
x = pde_var('state',1,s,d);     w = pde_var('in',1);
y = pde_var('sense',1);
switch kind
    case 'C'
        u = pde_var('control',1);   z = pde_var('out',2);   b = (s-a)*(1-(s-a));
        PDE = [diff(x,t)==diff(x,s,2)+10*x+b*u+b*w;
               z==[int(x,s,d); u];
               y==subs(diff(x,s),s,d(2));
               subs(x,s,d(1))==0; subs(x,s,d(2))==0];
    case 'O'
        z = pde_var('out',1);
        PDE = [diff(x,t)==diff(x,s,2)+w;
               z==int(x,s,d)+w;
               y==subs(diff(x,s),s,d(2));
               subs(x,s,d(1))==0; subs(x,s,d(2))==0];
end
evalc('PIE = convert(PDE,''pie'');');
end

function E = errsys(PIE,L)
% the error system of the observer gain L: T e_t = (A + L C2) e + (B1 + L
% D21) w, z = C1 e + D11 w
E = piess(PIE.T,PIE.A + L*PIE.C2,PIE.B1 + L*PIE.D21,PIE.C1,PIE.D11);
end
