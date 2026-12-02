function chk_dq(label)
% CHK_DQ(LABEL) checks the gains extracted by the direct-form synthesis
% prototypes (12/01/2026): the relative residual of Q'*L = Z (estimator)
% or K*Q = W (controller), and the H-infinity gain of the closed loop with
% the extracted gain by PIETOOLS_Hinf_gain 'Q' (in 1-D with the witness,
% a lower bound on the true gain). For the controller both extractions:
% the prototype's getController(Q,W) (fits K*Q' = W, since getController
% takes its operator as self-adjoint) and getController(Q',W) (fits K*Q = W).
% LABEL = '<plant>_<est|ctl>[_<variants>]', plant wav1, wav2 (the damped
% wave twins of study3d), variants h2, wt joined by '+'. Rows CHK in the
% diary chk_<LABEL>_diary.log beside this file.
here = fileparts(mfilename('fullpath'));
diary(fullfile(here,['chk_' label '_diary.log']));
root = 'C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS';
if ~ispc,   root = '/scratch/mpeet/pietools/nd1130/PIETOOLS';   end
if isempty(which('poslpivar')),  run(fullfile(root,'pietools_path_update.m'));  end
addpath(here);
warning('off','sopvar:noncanonicalMultiplier');   warning('off','sdopvar:noncanonicalMultiplier');
fprintf('--- %s (%s)\n',label,datestr(now,'yyyy-mm-dd HH:MM:SS'));
parts = strsplit(label,'_');    plant = parts{1};   ex = parts{2};
vars = {};  if numel(parts)>=3,  vars = strsplit(parts{3},'+');  end
h2 = any(strcmp(vars,'h2'));    wt = any(strcmp(vars,'wt'));
tree = any(strcmp(vars,'tree'));    % variant tree: the toolbox executives with FORM 'Q' (since 12/01 16:20)
% The plant: study3d, case wav1/wav2 (a = 1, c = 1)
pvar s1 s2
clear stateNameGenerator
nd = str2double(plant(4));  sv = [s1;s2];   s = sv(1:nd);   dom = repmat([0,1],nd,1);
x1 = pde_var(1,s,dom);
if h2,  x2 = pde_var(1,s,dom,2*ones(nd,1));   else,   x2 = pde_var(1,s,dom);   end
w = pde_var('in',1,s,dom);   z = pde_var('out',1);
lap = 0;    for k = 1:nd,   lap = lap + diff(x1,s(k),2);   end
xb = x1;    if h2,  xb = [x1;x2];   end
if strcmp(ex,'ctl')
    u = pde_var('control',1);   z = pde_var('out',2);
    wf = 1;     for k = 1:nd,   wf = wf*(s(k)*(1-s(k)));   end
    if wt,  w = wf*pde_var('in',1);   end
    PDE = [diff(x1,'t')==x2;   diff(x2,'t')==lap - 2*x2 + w + wf*u;   z==[int(x1,s,dom); u]];
else
    y = pde_var('sense',1);
    PDE = [diff(x1,'t')==x2;   diff(x2,'t')==lap - 2*x2 + w;   z==int(x1,s,dom);   y==int(x2,s,dom)];
end
for k = 1:nd,   PDE = [PDE; subs(xb,s(k),0)==0;   subs(xb,s(k),1)==0];   end %#ok<AGROW>
PIE = convert_PIETOOLS_PDE(PDE);
st = lpisettings('light');  st.sop.verbose = true;
% The synthesis and the extraction residuals
t0 = tic;
if strcmp(ex,'est')
    if tree,    [~,L,gam,P,Z,info] = PIETOOLS_Hinf_estimator(PIE,st,'Q');   % P = Q'
    else,       [~,L,gam,P,Z,info] = PIETOOLS_Hinf_estimator_dq(PIE,st);   % P = Q' (the prototype returns the adjoint)
    end
    gains = {L};    names = {'L'};
    res = sqrt(trR((P*L-Z)'*(P*L-Z))/trR(Z'*Z));
    resv = res;
else
    if tree     % the toolbox executive: P = Q, K from K*Q = W
        [~,K,gam,P,Z,info] = PIETOOLS_Hinf_control(PIE,st,'Q');
        gains = {K};    names = {'K'};
        resv = sqrt(trR((K*P-Z)*(K*P-Z)')/trR(Z*Z'));
    else
    [~,K,gam,P,Z,info] = PIETOOLS_Hinf_control_dq(PIE,st);     % P = Q, Z = W, K = getController(Q,W)
    Kf = getController(P',Z);                                  % K' = argmin ||W' - Q'*K'||: K*Q = W
    gains = {K, Kf};    names = {'K(Q)','K(Q'')'};
    resv = [sqrt(trR((K*P-Z)*(K*P-Z)')/trR(Z*Z')), sqrt(trR((Kf*P-Z)*(Kf*P-Z)')/trR(Z*Z'))];
    end
end
tsyn = toc(t0);
h = info.hist(end);
fprintf('CHK %s synthesis: %s, gamma %.8g, relres %.2g, eta %.2g, nx %d, m %d, %.1f s\n',label,info.status,gam,h.relres,h.eta,info.shape.nx,info.shape.m,tsyn);
% The closed loop with each extracted gain, analysed by the gain executive 'Q'
for k = 1:numel(gains)
    G = gains{k};
    PIEc = PIE;
    if strcmp(ex,'est')     % error e = x - xhat: T e' = (A + L*C2) e + (B1 + L*D21) w, z = C1 e + D11 w
        PIEc.A = PIE.A + G*PIE.C2;
        try,    if ~(PIE.D21==0),   PIEc.B1 = PIE.B1 + G*PIE.D21;   end;   catch,  end   % D21 = 0 here (y = int x2)
    else                    % u = K x: T x' = (A + B2*K) x + B1 w, z = (C1 + D12*K) x + D11 w
        PIEc.A = PIE.A + PIE.B2*G;
        PIEc.C1 = PIE.C1 + PIE.D12*G;
    end
    t0 = tic;   gcl = NaN;  lb = NaN;   stc = 'ERR';    hc = struct('relres',NaN,'eta',NaN);
    try
        [~,~,gcl,ic] = PIETOOLS_Hinf_gain(PIEc,st,'Q');
        stc = ic.status;    hc = ic.hist(end);
        if isfield(ic,'gain_lb'),   lb = ic.gain_lb;    end
    catch ME
        fprintf('%s\n',getReport(ME,'basic','hyperlinks','off'));
    end
    fprintf('CHK %s %s: residual %.3g; closed loop %s, bound %.8g (synthesis %.8g, ratio %.4f), relres %.2g, eta %.2g, witness %.8g, %.1f s\n', ...
        label,names{k},resv(k),stc,gcl,gam,gcl/gam,hc.relres,hc.eta,lb,toc(t0));
end
fprintf('--- done (%s)\n',datestr(now,'yyyy-mm-dd HH:MM:SS'));
diary off
end

function t = trR(X)
% T = TRR(X): the trace of an 'opvar' X from R^n to R^n (the sum over the
% diagonal blocks of its container), e.g. the squared Hilbert-Schmidt norm
% of R when X = R'*R with R: R^n -> L2.
t = 0;
for i = 1:min(size(X.C))
    b = X.C{i,i};
    if ~isempty(b),     t = t + trace(full(b.params{1}));   end
end
end
