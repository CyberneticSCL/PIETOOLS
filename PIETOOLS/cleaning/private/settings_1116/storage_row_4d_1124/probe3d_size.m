function probe3d_size(label)
% PROBE3D_SIZE(LABEL) the stability executive, form 'P', at HEAD, up to
% the 'Size:' line of sossolve (the runner stops the run there, before
% the solve): the certificate estimate and the SDP size (variables, m).
% LABEL = <plant>_<tier>: plant 'dir' is the Dirichlet heat equation of
% probe4d_pipe in 3 variables; plant 'ex53' is the library example
% PIETOOLS_PDE_Ex_3D_Reaction_Diffusion_Eq (mixed conditions, shipped
% with the stripped tier).
here = fileparts(mfilename('fullpath'));
diary(fullfile(here,[label '_diary.log']));
root = 'C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS';
if isempty(which('poslpivar')),  run(fullfile(root,'pietools_path_update.m'));  end
warning('off','sopvar:noncanonicalMultiplier');
warning('off','sdopvar:noncanonicalMultiplier');
fprintf('--- %s (%s)\n',label,datestr(now,'yyyy-mm-dd HH:MM:SS'));
k = strfind(label,'_');     plant = label(1:k(1)-1);    tier = label(k(1)+1:end);
if strcmp(plant,'dir')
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
else
    [PDE,stx] = PIETOOLS_PDE_Ex_3D_Reaction_Diffusion_Eq(0,{});
    fprintf('%s shipped st: lpi.pos.len_com{3} %s, sop.dw_feas %s\n',label, ...
            mat2str(stx.lpi.pos.len_com{3}),mat2str(stx.sop.dw_feas));
end
PIE = convert_PIETOOLS_PDE(PDE);
t0 = tic;
try
    [~,~,info] = PIETOOLS_stability(PIE,lpisettings(tier),'P');
    fprintf('%s executive done %.1f s\n',label,toc(t0));   disp(info)
catch ME
    fprintf('%s executive ERR %.1f s\n%s\n',label,toc(t0),getReport(ME,'extended','hyperlinks','off'));
end
diary off
end
