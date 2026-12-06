function t56_caps(label)
% T56_CAPS(LABEL): per direction of example 56 (light), Jmax(T), the cap of
% exec_tools (Jmax(T) + cap_delta + 2(len_a-1)), and whether T integrates
% there (int_dirs); no LPI. MMP, 12/04/2026.
here = fileparts(fileparts(mfilename('fullpath')));
diary(fullfile(here,'logs',[label '_diary.log']));
p = strsplit(path,pathsep);
p = p(startsWith(lower(p),lower('C:\Users\mpeet\OneDrive\Documents\GitHub\PIETOOLS')));
if ~isempty(p),  rmpath(p{:});  end
run(fullfile(here,'head','PIETOOLS','pietools_path_update.m'));
evalin('base','silent_initialize_pde = true;');
[PDE_t,st] = PIETOOLS_PDE_Ex_2D_Delayed_Heat_Eq_Fridman(0,{});
PDE = initialize_PIETOOLS_PDE(PDE_t,true);  PIE = convert_PIETOOLS_PDE(PDE);   PIE = exec_pie(PIE);
st = exec_sop_settings(st);     tl = exec_tools(PIE,st);
[~,~,ti] = get_lift_degs(PIE.T,struct());
X = PIE.T'*PIE.T;   % any target over the registry
fprintf('CAPS vars {%s}: Jmax(T) [%s], cap_delta %g, capfor [%s], capfor with qi=1 [%s], qi=2 [%s]\n', ...
    strjoin(PIE.T.vars,','),num2str(ti.Jmax),tl.sop.cap_delta,num2str(tl.capfor(X)),num2str(tl.capfor(X,1)),num2str(tl.capfor(X,2)));
diary off
end
