function ds_setup(H)
% DS_SETUP(H) puts the export H, and no other PIETOOLS copy, on the path,
% asserts that each name the harness calls resolves once, inside H, and
% writes DS_POS.M to a temporary folder: the local functions of
% executives/PIETOOLS_positivity.m of the main checkout (COEF_MAX,
% OPNORM_BOUND, ND_BOUND, RESCALE_DOM, MONO_MAP and their helpers), read
% from its text, behind a dispatcher ds_pos(name,args...). The executive is
% not in the export (uncommitted on 12/03/2026).
% The saved path holds the main checkout, so its entries are removed first
% (restoredefaultpath would also drop MOSEK and SeDuMi). The harness folder
% is the current folder.
% MMP, 12/03/2026.
p = strsplit(path,pathsep);
p = p(startsWith(lower(p),lower('C:\Users\mpeet\OneDrive\Documents\GitHub\PIETOOLS')));
if ~isempty(p),  rmpath(p{:});  end
addpath(genpath(H));
names = {'PIETOOLS_stability','PIETOOLS_Hinf_gain','lpi_ineq','pie_disc','pie2piesim','piess', ...
         'eye_opvar','opvar','dopvar','sopvar','pde_var','exec_info','lpi_solve_loop', ...
         'getsol_lpivar','lpisettings','exec_sop_settings','gamma_of_cell','pie_witness'};
% (convert is a method of @pde_struct and of the legacy @sys: two files by design)
Hn = lower(strrep(H,'/','\'));
for i = 1:numel(names)
    w = which(names{i},'-all');
    w = w(~startsWith(w,'built-in') & ~contains(w,'is a built-in') & ~startsWith(lower(w),lower(matlabroot)));
    if numel(w)~=1 || ~startsWith(lower(w{1}),Hn)
        error('ds_setup:path','%s resolves %d times: %s',names{i},numel(w),strjoin(w,' | '));
    end
end
% The bound and rescaling functions of the positivity executive
src = fileread('C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/executives/PIETOOLS_positivity.m');
i0 = strfind(src,'function m = coef_max(D)');
if isempty(i0),     error('ds_setup:src','COEF_MAX not found in PIETOOLS_positivity.m');    end
tmp = fullfile(tempdir,'ds_pos');   if ~exist(tmp,'dir'),   mkdir(tmp);     end
txt = ['function varargout = ds_pos(name,varargin)',newline, ...
       'f = str2func(name);  [varargout{1:nargout}] = f(varargin{:});',newline,'end',newline,newline,src(i0:end)];
fid = fopen(fullfile(tmp,'ds_pos.m'),'w');  fwrite(fid,txt);    fclose(fid);
addpath(tmp);   rehash;
warning('off','opvar:opvarField');
v = ver('MATLAB');
fprintf('## ds_setup: %d names resolve once in %s; ds_pos from %d bytes of PIETOOLS_positivity.m (checksum %d); MATLAB %s; %s\n', ...
        numel(names),H,numel(src)-i0+1,mod(sum(double(src(i0:end)).*(1:numel(src)-i0+1)),2^31),v.Version,char(datetime('now')));
end
