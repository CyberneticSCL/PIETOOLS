function t56_lvcmp(label)
% T56_LVCMP(LABEL): lpivar of the patched export (byvar) against the
% original (lvorig/lpivar_orig.m) on the PIE T of e3_dde, example 56, 73 and
% 74, at degrees 1, [1 2 2] and [2 2 2]: the same decision variables and the
% same blocks (vars, ZL, ZR, params A and B). MMP, 12/04/2026.
here = fileparts(fileparts(mfilename('fullpath')));
diary(fullfile(here,'logs',[label '_diary.log']));
p = strsplit(path,pathsep);
p = p(startsWith(lower(p),lower('C:\Users\mpeet\OneDrive\Documents\GitHub\PIETOOLS')));
if ~isempty(p),  rmpath(p{:});  end
run(fullfile(here,'head','PIETOOLS','pietools_path_update.m'));
addpath(fullfile(here,'tools'));    addpath(fullfile(here,'lvorig'));
evalin('base','silent_initialize_pde = true;');
mk = {@() e3_dde(0,{}), @() PIETOOLS_PDE_Ex_2D_Delayed_Heat_Eq_Fridman(0,{}), ...
      @() PIETOOLS_PDE_Ex_3D_Damped_Wave_Eq(0,{}), @() PIETOOLS_PDE_Ex_3D_Transport_Reaction_Eq(0,{})};
nm = {'e3','56','73','74'};
if contains(label,'low')     % one and two variables: e2_dde, 43, and a 1-D library PDE
    mk = {@() e2_dde(0,{}), @() PIETOOLS_PDE_Ex_Heat_Eq_w_Interior_Delay(0,{}), @() PIETOOLS_PDE_Ex_Unstable_ReactionDiffusion(0,{})};
    nm = {'e2','43','1D'};
end
degs = {1,[1 2 2],[2 2 2]};
for c = 1:numel(mk)
    [PDE_t,st] = mk{c}();
    PDE = initialize_PIETOOLS_PDE(PDE_t,true);  PIE = convert_PIETOOLS_PDE(PDE);   PIE = exec_pie(PIE);
    for d = 1:numel(degs)
        prog = lpiprogram(PIE.vars(:,1),PIE.vars(:,2),PIE.dom,st);
        [p1,Q1] = lpivar(prog,PIE.T,degs{d});    [p2,Q2] = lpivar_orig(prog,PIE.T,degs{d});
        same = numel(p1.decvartable)==numel(p2.decvartable);
        for k = 1:numel(Q1.C)
            A = Q1.C{k};    B = Q2.C{k};
            if isempty(A)~=isempty(B),  same = false;  continue,  end
            if isempty(A),  continue,  end
            same = same && isequal(A.vars,B.vars) && isequal(A.ZL,B.ZL) && isequal(A.ZR,B.ZR) && ...
                   isequal(A.params.A,B.params.A) && isequal(A.params.B,B.params.B);
        end
        fprintf('CMP %s deg %s: %d dvars, identical %d\n',nm{c},mat2str(degs{d}),numel(p1.decvartable),same);
    end
end
diary off
end
