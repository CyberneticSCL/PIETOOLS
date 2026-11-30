function lib_sweep(root, label, n1, n2)
% Run PIESIM on every example of the two PIESIM libraries under root.
% Writes one line per example to <label>_sweep.txt in the current folder.
addpath(genpath(root));
fid = fopen([label '_sweep.txt'],'w');
fprintf(fid,'PIESIM -> %s\n', which('PIESIM'));
set(0,'DefaultFigureVisible','off');
for dim = 1:2
    if dim==1, nex = n1; N = 6; else, nex = n2; N = 4; end
    for ex = 1:nex
        msg = 'ran';
        try
            if dim==1
                evalc('[PDE,uinput] = examples_pde_library_PIESIM_1D(ex);');
            else
                evalc('[PDE,uinput] = examples_pde_library_PIESIM_2D(ex);');
            end
            opts = struct('plot','no','N',N,'tf',0.01,'dt',0.002,'intScheme',1);
            t0 = tic; evalc('sol = PIESIM(PDE,opts,uinput);'); dt = toc(t0);
            msg = sprintf('ran (%.1f s)', dt);
        catch e
            msg = ['ERROR ' strrep(e.message, newline, ' ')];
        end
        fprintf(fid,'%dD ex %2d: %s\n', dim, ex, msg);
        close all force;
    end
end
fclose(fid);
end
