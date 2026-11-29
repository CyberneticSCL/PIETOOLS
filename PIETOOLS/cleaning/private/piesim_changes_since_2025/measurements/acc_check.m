function acc_check(root, label)
% Error against the exact solution at tf for 2-D library examples 1, 3, 4
% (identical PDEs in the 2025 and HEAD libraries; only the ic syntax differs).
addpath(genpath(root));
fid = fopen([label '_acc.txt'],'w');
fprintf(fid,'PIESIM -> %s\n', which('PIESIM'));
syms sx sy st
sol = []; gr = []; PDE = []; uinput = [];
for ex = [1 3 4]
    try
        evalc('[PDE,uinput] = examples_pde_library_PIESIM_2D(ex);');
        opts = struct('plot','no','N',8,'tf',0.1,'dt',1e-3,'intScheme',1,'Norder',2);
        evalc('[sol,gr] = PIESIM(PDE,opts,uinput);');
        if isstruct(gr)
            gx = gr.phys(:,1); gy = gr.phys(:,2); X = sol.final.pde{2}(:,:,1);
        else
            gx = gr{1}; gy = gr{2}; X = sol.final.primary{4}(:,:,1);
        end
        Xe = double(subs(subs(subs(uinput.exact(1),st,sol.tf),sx,gx),sy,gy'));
        fprintf(fid,'2D ex %d: tf %.4g, max|x - exact| %.3e, max|exact| %.3e\n', ...
            ex, sol.tf, max(abs(X-Xe),[],'all'), max(abs(Xe),[],'all'));
    catch e
        fprintf(fid,'2D ex %d: ERROR %s\n', ex, e.message);
    end
end
fclose(fid);
end
