function probe_bis(label)
% PROBE_BIS(LABEL) the stability executive, form 'P', light tier, on the
% 3-variable Dirichlet heat equation, in the worktree C:/wt_<LABEL> of an
% older commit: the default path is restored first so nothing of the live
% repository shadows the worktree. The runner stops the run at the
% certificate estimate of lpi_ineq (commits that print it) or at the
% 'Size:' line of sossolve (older commits), before the solve.
here = fileparts(mfilename('fullpath'));
diary(fullfile(here,[label '_diary.log']));
root = ['C:/wt_' label '/PIETOOLS'];
msk = fileparts(which('mosekopt'));     % the solver is outside the repository
restoredefaultpath;
if ~isempty(msk),   addpath(msk);   end
run(fullfile(root,'pietools_path_update.m'));
if exist('PIETOOLS_stability_sop','file'),  ex = @PIETOOLS_stability_sop;  ls = @lpisettings_sop;  nmx = 'PIETOOLS_stability_sop';
else,                                       ex = @PIETOOLS_stability;      ls = @lpisettings;      nmx = 'PIETOOLS_stability';     end
w = strrep(which(nmx),'\','/');
assert(startsWith(w,root),'%s resolves to %s',nmx,w);
warning('off','sopvar:noncanonicalMultiplier');
warning('off','sdopvar:noncanonicalMultiplier');
fprintf('--- %s: %s (%s)\n',label,w,datestr(now,'yyyy-mm-dd HH:MM:SS'));
n = 3;
nm = arrayfun(@(k) sprintf('s%d',k),1:n,'UniformOutput',false);
s = polynomial(nm(:));
clear stateNameGenerator
x = pde_var(s,repmat([0 1],n,1));
rhs = diff(x,s(1),2);
for k = 2:n,    rhs = rhs + diff(x,s(k),2);    end
rhs = rhs + x;
PDE = diff(x,'t')==rhs;
for k = 1:n,    PDE = [PDE; subs(x,s(k),0)==0; subs(x,s(k),1)==0];    end
PIE = convert_PIETOOLS_PDE(PDE);
t0 = tic;
try
    [~,~,info] = ex(PIE,ls('light'),'P');
    fprintf('%s executive done %.1f s\n',label,toc(t0));   disp(info)
catch ME
    fprintf('%s executive ERR %.1f s\n%s\n',label,toc(t0),getReport(ME,'extended','hyperlinks','off'));
end
diary off
end
