function recert_run(kind)
% RECERT_RUN(KIND) recertifies a marginal result of 12/01-12/02 with the
% certificate fixed and the bound backed off (recert_gain.m; README.md):
%   'ex80', 'ex77'  the gain tests (direct form 'Q') of library examples 80, 77;
%   'wav2est'       the 2-D damped wave with both states in H2, estimator 'Q';
%   'wav2ctl'       the same with w and u through s1(1-s1)s2(1-s2), controller 'Q';
%   'ex75est'       example 75, estimator 'Q'.
% The synthesis cases fix the extracted gain (L or K) and recertify the
% closed loop. Back-offs 1e-3, then 1e-2. Diary recert_<KIND>_diary.log.
% MMP, 12/02/2026.
here = fileparts(mfilename('fullpath'));
diary(fullfile(here,['recert_' kind '_diary.log']));
root = 'C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS';
if ~ispc
    root = '/scratch/mpeet/pietools/srch1202/PIETOOLS';
    addpath('/scratch/mpeet/pietools/solvers/mosek/11.0/toolbox/r2019b');
end
if isempty(which('poslpivar')),  run(fullfile(root,'pietools_path_update.m'));  end
addpath(here);
warning('off','sopvar:noncanonicalMultiplier');   warning('off','sdopvar:noncanonicalMultiplier');
fprintf('--- recert %s (%s), %s\n',kind,datestr(now,'yyyy-mm-dd HH:MM:SS'),which('PIETOOLS_Hinf_gain_rc'));
deltas = [1e-3 3e-3 1e-2 3e-2];
switch kind
    case {'ex80','ex77','ex75est','ex80fix','ex77fix','ex75estfix','ex80v2','ex77v2','ex77fix2','ex77alt','ex77alt2'}
        fns = struct('ex80','PIETOOLS_PDE_Ex_2D_Wave_Eq_Disturbance', ...
                     'ex77','PIETOOLS_PDE_Ex_2D_Plate_Eq_Hinged', ...
                     'ex75est','PIETOOLS_PDE_Ex_3D_Reaction_Diffusion_Disturbance');
        fns.ex80fix = fns.ex80;     fns.ex77fix = fns.ex77;     % 12/02 06:30: gam fixed, Q free
        fns.ex75estfix = fns.ex75est;                           % 12/02 07:30: the closed loop, gam fixed
        fns.ex80v2 = fns.ex80;   fns.ex77v2 = fns.ex77;       % 12/02 08:00: recert_gain2
        fns.ex77fix2 = fns.ex77;                                 % 12/02 07:35: larger back-offs
        fns.ex77alt = fns.ex77;                                  % 12/02 09:05: other settings of the gain
        fns.ex77alt2 = fns.ex77;                                 % 12/02 11:05: psatz none; dD 1 with gam fixed
        f = fns.(kind);     o = cell(1,nargout(f));     [o{:}] = feval(f,0,{});
        st = o{end};        PIE = convert(initialize(o{1},true));
    case {'wav2est','wav2ctl','wav2estfix','wav2estv2'}
        [PIE,st] = wave2(strcmp(kind,'wav2ctl'));
    otherwise
        error('recert_run:kind','Unknown case %s.',kind);
end
st.sop.verbose = true;
switch kind
    case 'ex77alt'      % the gain of 77 under other settings: the minimizing solve and its gate
        V = {'file st (light, deg_Q{2} [0 1 1], dD 0)'; 'dD 1 (the tier lift)'; 'deg_Q{2} [1 1 1]'; ...
             'deg_Q{2} [0 2 2]'; 'psatz{2} none'};
        for v = 1:numel(V)
            s = st;
            switch v
                case 2,  s.lpi.ineq.dD = 1;
                case 3,  s.sop.deg_Q{2} = [1 1 1];
                case 4,  s.sop.deg_Q{2} = [0 2 2];
                case 5,  s.lpi.ineq.psatz{2} = 'none';
            end
            t0 = tic;
            try
                [pg,~,g,ig] = PIETOOLS_Hinf_gain(PIE,s,'Q');    h = ig.hist(end);
                fr = NaN;   if isfield(pg,'solinfo') && isfield(pg.solinfo,'info') && isfield(pg.solinfo.info,'feasratio'),  fr = pg.solinfo.info.feasratio;  end
                fprintf('RECERT ex77alt %s: %s, gam %.8g, eta %.2g, relres %.2g, fr %.3g, %d variables, m %d, %d pass(es), %.1f s\n', ...
                    V{v},ig.status,g,h.eta,h.relres,fr,h.ndv,h.m,numel(ig.hist),toc(t0));
            catch ME
                fprintf('RECERT ex77alt %s: error %s\n',V{v},ME.message);
            end
        end
    case 'ex77alt2'     % psatz{2} 'none' (minimizing), then dD 1 with gam fixed above its optimum 0.2230739, Q free
        s = st;     s.lpi.ineq.psatz{2} = 'none';     t0 = tic;
        [pg,~,g,ig] = PIETOOLS_Hinf_gain(PIE,s,'Q');    h = ig.hist(end);
        fr = NaN;   if isfield(pg,'solinfo') && isfield(pg.solinfo,'info') && isfield(pg.solinfo.info,'feasratio'),  fr = pg.solinfo.info.feasratio;  end
        fprintf('RECERT ex77alt psatz{2} none: %s, gam %.8g, eta %.2g, relres %.2g, fr %.3g, %d variables, m %d, %d pass(es), %.1f s\n', ...
            ig.status,g,h.eta,h.relres,fr,h.ndv,h.m,numel(ig.hist),toc(t0));
        s = st;     s.lpi.ineq.dD = 1;
        recert_fixgam(PIE,s,0.2230739,[1e-2 3e-2],'ex77 dD 1');
    case {'ex80','ex77'}
        if strcmp(kind,'ex77'),  deltas = [3e-3 1e-2 3e-2 1e-1];  end   % 12/02 05:45: 1e-3 failed
        recert_gain(PIE,st,deltas,kind);
    case {'ex80v2','ex77v2'}       % the projection onto every row in Q (and gam) alone
        recert_gain2(PIE,st,[1e-3 3e-3 1e-2 3e-2],kind);
    case 'wav2estv2'
        t0 = tic;   [~,L,gam,~,~,info] = PIETOOLS_Hinf_estimator(PIE,st,'Q');    h = info.hist(end);
        fprintf('RECERT %s estimator Q: %s, gam %.8g, eta %.2g, %.1f s\n',kind,info.status,gam,h.eta,toc(t0));
        PIEc = PIE;     PIEc.A = PIE.A + L*PIE.C2;
        try,    if ~(PIE.D21==0),   PIEc.B1 = PIE.B1 + L*PIE.D21;   end;    catch,  end
        recert_gain2(PIEc,st,[1e-3 3e-3 1e-2 3e-2],[kind ' closed loop, L fixed']);
    case 'ex77fix2'
        recert_fixgam(PIE,st,0.24342693,[1e-2 3e-2],kind);
    case {'ex80fix','ex77fix'}      % the bound of the minimizing solve (diaries recert_ex80/77), fixed above it
        g0 = struct('ex80fix',0.097239253,'ex77fix',0.24342693);
        recert_fixgam(PIE,st,g0.(kind),[1e-3 3e-3 1e-2 3e-2],kind);
    case {'wav2estfix','ex75estfix'}    % the closed loop with L fixed, gam fixed above a base, Q free
        t0 = tic;   [~,L,gam,~,~,info] = PIETOOLS_Hinf_estimator(PIE,st,'Q');    h = info.hist(end);
        fprintf('RECERT %s estimator Q: %s, gam %.8g, eta %.2g, %.1f s\n',kind,info.status,gam,h.eta,toc(t0));
        PIEc = PIE;     PIEc.A = PIE.A + L*PIE.C2;
        try,    if ~(PIE.D21==0),   PIEc.B1 = PIE.B1 + L*PIE.D21;   end;    catch,  end
        % base: the closed-loop bound of rc_wav2est (07:00); for 75, whose
        % closed-loop solve returned unknown, the synthesis bound
        g0 = struct('wav2estfix',0.096008152,'ex75estfix',gam);
        recert_fixgam(PIEc,st,g0.(kind),[1e-3 3e-3 1e-2 3e-2],[kind ' closed loop, L fixed']);
    case {'wav2est','ex75est'}      % e = x - xhat: T e' = (A + L*C2) e + (B1 + L*D21) w
        t0 = tic;   [~,L,gam,~,~,info] = PIETOOLS_Hinf_estimator(PIE,st,'Q');    h = info.hist(end);
        fprintf('RECERT %s estimator Q: %s, gam %.8g, eta %.2g, %.1f s\n',kind,info.status,gam,h.eta,toc(t0));
        PIEc = PIE;     PIEc.A = PIE.A + L*PIE.C2;
        try,    if ~(PIE.D21==0),   PIEc.B1 = PIE.B1 + L*PIE.D21;   end;    catch,  end
        recert_gain(PIEc,st,deltas,[kind ' closed loop, L fixed']);
    case 'wav2ctl'                  % u = K x: T x' = (A + B2*K) x + B1 w, z = (C1 + D12*K) x
        t0 = tic;   [~,K,gam,~,~,info] = PIETOOLS_Hinf_control(PIE,st,'Q');      h = info.hist(end);
        fprintf('RECERT %s controller Q: %s, gam %.8g, eta %.2g, %.1f s\n',kind,info.status,gam,h.eta,toc(t0));
        PIEc = PIE;     PIEc.A = PIE.A + PIE.B2*K;  PIEc.C1 = PIE.C1 + PIE.D12*K;
        recert_gain(PIEc,st,deltas,[kind ' closed loop, K fixed']);
end
fprintf('--- done (%s)\n',datestr(now,'yyyy-mm-dd HH:MM:SS'));
diary off
end

function [PIE,st] = wave2(ctl)
% The 2-D damped wave twin of chk_dq.m (12/01/2026), a = c = 1, both states in
% H2 with Dirichlet conditions; estimator plant z = int x1, y = int x2;
% controller plant w(t), u(t) through s1(1-s1)s2(1-s2), z = [int x1; u].
pvar s1 s2
clear stateNameGenerator
s = [s1;s2];    dom = [0,1;0,1];
x1 = pde_var(1,s,dom);  x2 = pde_var(1,s,dom,[2;2]);
w = pde_var('in',1,s,dom);  z = pde_var('out',1);
lap = diff(x1,s1,2) + diff(x1,s2,2);
xb = [x1;x2];
if ctl
    u = pde_var('control',1);   z = pde_var('out',2);
    wf = s1*(1-s1)*s2*(1-s2);   w = wf*pde_var('in',1);
    PDE = [diff(x1,'t')==x2;   diff(x2,'t')==lap - 2*x2 + w + wf*u;   z==[int(x1,s,dom); u]];
else
    y = pde_var('sense',1);
    PDE = [diff(x1,'t')==x2;   diff(x2,'t')==lap - 2*x2 + w;   z==int(x1,s,dom);   y==int(x2,s,dom)];
end
for k = 1:2,    PDE = [PDE; subs(xb,s(k),0)==0;   subs(xb,s(k),1)==0];   end %#ok<AGROW>
PIE = convert_PIETOOLS_PDE(PDE);
st = lpisettings('light');
end
