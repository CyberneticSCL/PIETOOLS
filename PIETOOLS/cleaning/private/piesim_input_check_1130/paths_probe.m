function paths_probe(label)
% PIESIM on the DDE of the manual (Ch. 6), and on PIE input in 1-D and 2-D
% (heat equations, converted with convert_PIETOOLS_PDE): must run as before.
root = 'C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS';
addpath(genpath(root));
fid = fopen([label '.txt'],'w');
opts = struct('plot','no','N',6,'tf',0.05,'dt',0.005);
% DDE, as in PIETOOLS_Code_Illustrations_Ch6_PIESIM
DDE.A0 = [-1 2;0 1];      DDE.Ai{1} = [.6 -.4; 0 0];
DDE.Ai{2} = [0 0; 0 -.5]; DDE.B1 = [1;1];
DDE.B2 = [0;1];           DDE.C1 = [1 0;0 1;0 0];
DDE.D12=[0;0;.1];         DDE.tau = [1,2];
u.ic = [1,1];
report(fid,'DDE (Ch. 6)',@() PIESIM(DDE,opts,u));
% PIE input, 1-D and 2-D Dirichlet heat equations
for n = [1 2]
    nm = arrayfun(@(k) sprintf('s%d',k),1:n,'UniformOutput',false);
    s = polynomial(nm(:));
    clear stateNameGenerator
    x = pde_var(s,repmat([0 1],n,1));
    rhs = diff(x,s(1),2);
    for k = 2:n,    rhs = rhs + diff(x,s(k),2);    end
    PDE = diff(x,'t')==rhs;
    for k = 1:n,    PDE = [PDE; subs(x,s(k),0)==0; subs(x,s(k),1)==0];    end %#ok<AGROW>
    PDE = initialize(PDE);
    PIE = convert_PIETOOLS_PDE(PDE);
    report(fid,sprintf('PDE input, %d variable(s)',n),@() PIESIM(PDE,opts));
    report(fid,sprintf('PIE input, %d variable(s)',n),@() PIESIM(PIE,opts));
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
