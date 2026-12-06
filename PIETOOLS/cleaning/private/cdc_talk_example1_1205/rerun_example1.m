% RERUN_EXAMPLE1 reruns Table II, Example 1 of Peet, "Hierarchical
% Stability and Lyapunov Conditions for Linear PDEs" (CDC 2026): the
% linearized Saint-Venant-Exner model of Diagne, Bastin, Coron (2012),
%   x_t = Mm x - Lm x_s,   x = (x1, x2, x3),  Lm = diag(lm1<0<lm2<lm3),
% with Mm, Lm, K built by the formulas of PIETOOLS_PDE_Ex_Diagne.m.
% Three models:
%   A  as published: OUTGOING traces prescribed,
%        x1(0) = chi2 x2(0) + chi3 x3(0),  x2(1) = pi2 x1(1),  x3(1) = pi3 x1(1),
%      gains k1 = 1, k2 = 2 (the PIETOOLS 2025 library example);
%   B  INCOMING traces prescribed, gains k1 = 1, k2 = 2,
%        x1(1) = chi2 x2(1) + chi3 x3(1),  x2(0) = pi2 x1(0),  x3(0) = pi3 x1(0);
%   C  incoming traces, gains k1 = -0.5, k2 = -4.5 (the library default since
%      11/21/2026).
% Tests (PIETOOLS_stability forms; paper alpha = eps = 1e-3, so the margins
% are 1e-3 and epneg = alpha/2 for the exponential forms):
%   'Q' epneg 0 (Lemma 7.1), 'P' epneg 0 (7.3), 'Q' epneg 5e-4 (8.1),
%   'P' epneg 5e-4 (8.3), 'FQ' (9.1), 'FP' (9.3); FE forms are homogeneous
%   in (P, epneg), so epneg = 1 there.
% PIE stability (Lemmas 7.2, 8.2) is not run: x = x_s, so T is compact and
% Q T >= eps I has no solution.
% Output: results.mat and a printed table. Run from any folder.
% MMP, 12/05/2026.

r = 'C:\Users\mpeet\OneDrive\Documents\GitHub\PIETOOLS\PIETOOLS';
addpath(genpath(fullfile(r,'executives')), genpath(fullfile(r,'lpi_programming')), ...
    genpath(fullfile(r,'settings')));
here = fileparts(mfilename('fullpath'));

% Model data, as in PIETOOLS_PDE_Ex_Diagne.m with its default parameters
Hs = 1;  Vs = 1;  g = 10;  Cf = 1;
Lm = diag(sort(eig([Vs,Hs,0;g,Vs,g;0,1*Vs^2,0])));
lm1 = Lm(1,1);  lm2 = Lm(2,2);  lm3 = Lm(3,3);
al1 = Cf*(3*Vs - 2*lm1) * Vs/Hs * lm1/((lm1-lm2)*(lm1-lm3));
al2 = Cf*(3*Vs - 2*lm2) * Vs/Hs * lm2/((lm2-lm3)*(lm2-lm1));
al3 = Cf*(3*Vs - 2*lm3) * Vs/Hs * lm3/((lm3-lm1)*(lm3-lm2));
Mm = [al1*ones(3,1), al2*ones(3,1), al3*ones(3,1)];
a21 = (lm1 - lm2) * (1+ ((lm1-Vs) * (lm2-Vs))/(g*Hs));
a32 = (lm2 - lm3) * (1+ ((lm2-Vs) * (lm3-Vs))/(g*Hs));
a13 = (lm3 - lm1) * (1+ ((lm3-Vs) * (lm1-Vs))/(g*Hs));
c21 = (lm3/g) * (lm1 - lm2);
c32 = (lm1/g) * (lm2 - lm3);
c13 = (lm2/g) * (lm3 - lm1);
gain = @(k1,k2) deal((a21 - c21*k1)/(a32 - c32*k1), (a13 - c13*k1)/(a32 - c32*k1), ...
    ((lm2 - Vs)/(lm1 - Vs)) * ((g + (lm2-Vs)*k2)/(g + (lm1-Vs)*k2)), ...
    ((lm3 - Vs)/(lm1 - Vs)) * ((g + (lm3-Vs)*k2)/(g + (lm1-Vs)*k2)));

models = struct('name',{'A','B','C'},'orient',{'out','in','in'},'k',{[1 2],[1 2],[-0.5 -4.5]});
tests = struct('lemma',{'7.1','7.3','8.1','8.3','9.1','9.3'}, ...
               'notion',{'Lyap PIE2PDE','Lyap PDE','Exp PIE2PDE','Exp PDE','FE PIE2PDE','FE PDE'}, ...
               'form',{'Q','P','Q','P','FQ','FP'},'epneg',{0,0,5e-4,5e-4,1,1});

fprintf('Lm = diag(%.4g, %.4g, %.4g);  Mm row = [%.4g %.4g %.4g]\n', lm1, lm2, lm3, al1, al2, al3);
res = cell(numel(models),numel(tests));
pvar s t
for m = 1:numel(models)
    [pi2,pi3,chi2,chi3] = gain(models(m).k(1),models(m).k(2));
    if strcmp(models(m).orient,'out')   % outgoing traces prescribed (published)
        K1 = [1 -chi2 -chi3; 0 0 0; 0 0 0];   K2 = [0 0 0; -pi2 1 0; -pi3 0 1];
    else                                % incoming traces prescribed
        K1 = [0 0 0; -pi2 1 0; -pi3 0 1];   K2 = [1 -chi2 -chi3; 0 0 0; 0 0 0];
    end
    fprintf('\n=== Model %s (%s traces, k1 = %g, k2 = %g): pi2 %.4g, pi3 %.4g, chi2 %.4g, chi3 %.4g\n', ...
        models(m).name, models(m).orient, models(m).k, pi2, pi3, chi2, chi3);
    disp('K1 ='); disp(K1);   disp('K2 ='); disp(K2);
    x = pde_var(3,s,[0,1]);
    PDE = initialize([diff(x,t) == Mm*x - Lm*diff(x,s);
                      K1*subs(x,s,0) + K2*subs(x,s,1) == 0]);
    try
        PIE = convert(PDE,'pie');
    catch err
        fprintf('convert failed: %s\n', err.message);
        continue
    end
    for k = 1:numel(tests)
        st = lpisettings('heavy');
        st.eppos = 1e-3;   st.eppos2 = 1e-3;   st.epneg = tests(k).epneg;
        tic;
        try
            [~,~,info] = PIETOOLS_stability(PIE,st,tests(k).form);
            res{m,k} = struct('status',info.status,'certified',info.certified,'time',toc);
        catch err
            res{m,k} = struct('status',['error: ' err.message],'certified',false,'time',toc);
        end
        fprintf('  [%s] %-13s Lemma %s form %-2s epneg %-6g : %s (certified %d), %.1f s\n', ...
            models(m).name, tests(k).notion, tests(k).lemma, tests(k).form, tests(k).epneg, ...
            res{m,k}.status, res{m,k}.certified, res{m,k}.time);
    end
end
save(fullfile(here,'results.mat'),'res','models','tests','Lm','Mm');

fprintf('\nSUMMARY (X = certified)\n%-6s', 'Model');
fprintf(' %-13s', tests.notion);  fprintf('\n');
for m = 1:numel(models)
    fprintf('%-6s', models(m).name);
    for k = 1:numel(tests)
        if isempty(res{m,k}), c = '-'; elseif res{m,k}.certified, c = 'X'; else, c = '.'; end
        fprintf(' %-13s', c);
    end
    fprintf('\n');
end
