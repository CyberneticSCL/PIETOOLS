function paths_head()
% The same path checks with the HEAD (unedited) PIESIM_input_check first on the path.
root = 'C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS';
addpath(genpath(root));
addpath(fullfile(pwd,'headfile'));          % shadow the edited file with the HEAD version
w = strrep(which('PIESIM_input_check'),'\','/');
assert(contains(w,'/headfile/'),'PIESIM_input_check resolves to %s',w);
rmpath(fullfile(pwd,'headfile'));  % paths_probe re-adds genpath(root); put headfile on top again inside a wrapper
paths_probe_shadow();
end

function paths_probe_shadow()
root = 'C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS';
addpath(genpath(root));
addpath(fullfile(pwd,'headfile'));
w = strrep(which('PIESIM_input_check'),'\','/');
fid = fopen('paths_head.txt','w');
fprintf(fid,'PIESIM_input_check -> %s\n', w);
opts = struct('plot','no','N',6,'tf',0.05,'dt',0.005);
n = 2;
nm = arrayfun(@(k) sprintf('s%d',k),1:n,'UniformOutput',false);
s = polynomial(nm(:));
clear stateNameGenerator
x = pde_var(s,repmat([0 1],n,1));
PDE = diff(x,'t')==diff(x,s(1),2)+diff(x,s(2),2);
for k = 1:n,    PDE = [PDE; subs(x,s(k),0)==0; subs(x,s(k),1)==0];    end %#ok<AGROW>
PDE = initialize(PDE);
PIE = convert_PIETOOLS_PDE(PDE);
try
    evalc('PIESIM(PIE,opts);');
    fprintf(fid,'PIE input, 2 variables (HEAD file): ran\n');
catch e
    fprintf(fid,'PIE input, 2 variables (HEAD file): ERROR %s | at %s line %d\n', e.message, e.stack(1).name, e.stack(1).line);
end
fclose(fid);
end
