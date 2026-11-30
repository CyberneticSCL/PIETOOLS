function dim3_probe(label)
% PIESIM on the Dirichlet heat equation in n = 3 and 4 spatial variables,
% given as a PDE and (n = 3) as its PIE. Prints the error and its top frame.
root = 'C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS';
addpath(genpath(root));
w = strrep(which('PIESIM'),'\','/');
assert(strcmpi(w,[root '/PIESIM/PIESIM_routines/PIESIM.m']),'PIESIM resolves to %s',w);
fid = fopen([label '.txt'],'w');
opts = struct('plot','no','N',4,'tf',0.01,'dt',0.005);
for n = [3 4]
    nm = arrayfun(@(k) sprintf('s%d',k),1:n,'UniformOutput',false);
    s = polynomial(nm(:));
    clear stateNameGenerator
    x = pde_var(s,repmat([0 1],n,1));
    rhs = diff(x,s(1),2);
    for k = 2:n,    rhs = rhs + diff(x,s(k),2);    end
    PDE = diff(x,'t')==rhs;
    for k = 1:n,    PDE = [PDE; subs(x,s(k),0)==0; subs(x,s(k),1)==0];    end %#ok<AGROW>
    PDE = initialize(PDE);
    report(fid, sprintf('PDE, %d variables',n), @() PIESIM(PDE,opts));
    if n==3
        PIE = convert_PIETOOLS_PDE(PDE);
        report(fid, sprintf('PIE (%s), %d variables',class(PIE),n), @() PIESIM(PIE,opts));
    end
end
fclose(fid);
end

function report(fid, what, f)
try
    evalc('f();');
    fprintf(fid,'%s: ran\n', what);
catch e
    fprintf(fid,'%s: ERROR [%s] %s | at %s line %d\n', what, e.identifier, ...
        strrep(e.message,newline,' '), e.stack(1).name, e.stack(1).line);
end
end
