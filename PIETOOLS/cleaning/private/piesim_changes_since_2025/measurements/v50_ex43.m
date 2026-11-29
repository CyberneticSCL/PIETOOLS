% Run the 2025 release (v5.0 export) PIESIM on 1-D library examples 41 and 43.
root = fullfile(pwd,'v50','PIETOOLS');
addpath(genpath(root));
fprintf('PIESIM -> %s\nopvar -> %s\n', which('PIESIM'), which('opvar'));
for ex = [41 43]
    try
        evalc('[PDE,uinput] = examples_pde_library_PIESIM_1D(ex);');
        opts.plot = 'no'; opts.N = 8; opts.tf = 0.01; opts.dt = 0.001;
        evalc('sol = PIESIM(PDE,opts,uinput);');
        fprintf('v5.0 example %d: ran\n', ex);
    catch e
        fprintf('v5.0 example %d: ERROR %s\n', ex, e.message);
    end
end
