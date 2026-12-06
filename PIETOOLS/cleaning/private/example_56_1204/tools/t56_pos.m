function t56_pos(label)
% T56_POS(LABEL): does LPI_INEQ certify positive operators with the
% cross-dimension blocks of the delay PIE, in 2 and in 3 variables?
% e2_dde / e3_dde (the scalar delay equation over 1 / 2 trivial directions,
% autonomous_1203): with T, A of the PIE (container, after exec_pie),
%   P1 = I + T'T >= 0.5 I,   P2 = I + A'A >= 0.5 I     (true: must certify),
%   P0 = T'T >= 0.5 I                                   (false: T compact).
% PIETOOLS_positivity at the light tier; export of HEAD 1ab117f4 (head/).
% MMP, 12/04/2026.
here = fileparts(fileparts(mfilename('fullpath')));
diary(fullfile(here,'logs',[label '_diary.log']));
p = strsplit(path,pathsep);
p = p(startsWith(lower(p),lower('C:\Users\mpeet\OneDrive\Documents\GitHub\PIETOOLS')));
if ~isempty(p),  rmpath(p{:});  end
run(fullfile(here,'head','PIETOOLS','pietools_path_update.m'));
addpath(fullfile(here,'tools'));
fprintf('## %s\n## %s\n## %s\n',which('PIETOOLS_positivity'),which('lpi_ineq'),which('e3_dde'));
evalin('base','silent_initialize_pde = true;');
for nv = [2 3]
    [PDE_t,st] = feval(sprintf('e%d_dde',nv),0,{});
    PDE = initialize_PIETOOLS_PDE(PDE_t,true);  PIE = convert_PIETOOLS_PDE(PDE);
    PIE = exec_pie(PIE);    T = PIE.T;  A = PIE.A;
    tl = exec_tools(PIE,st);    I = tl.eye(1,1);
    fprintf('nv %d: T %s, spaces out %s\n',nv,class(T),strjoin(cellfun(@(c) ['{' strjoin(c,',') '}'],opvar_space_list(T,'out'),'UniformOutput',false),' '));
    cases = {'P1 = I + T''T, ep 0.5',I + T'*T,0.5; 'P2 = I + A''A, ep 0.5',I + A'*A,0.5; 'P0 = T''T, ep 0.5 (false)',T'*T,0.5};
    for k = 1:size(cases,1)
        t0 = tic;
        try
            [prog,info] = PIETOOLS_positivity(cases{k,2},st,cases{k,3});
            nd = numel(prog.decvartable);
            fprintf('RESULT nv %d %-28s certified %d  res %.2e  status %s  dvars %d  %.1f s\n',nv,cases{k,1}, ...
                info.certified,getf(info,'res'),char(string(getf(info,'status'))),nd,toc(t0));
        catch ME
            fprintf('RESULT nv %d %-28s ERROR %s (%s)  %.1f s\n',nv,cases{k,1},ME.message,ME.identifier,toc(t0));
        end
    end
end
diary off
end

function v = getf(s,f)
v = NaN;    if isfield(s,f) && ~isempty(s.(f)),  v = s.(f);  end
end
