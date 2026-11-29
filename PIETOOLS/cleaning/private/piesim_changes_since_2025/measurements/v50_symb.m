% 2025 release (v5.0 export): symbolic integration (intScheme = 2) with a disturbance, 2-D example 2
root = fullfile(pwd,'v50','PIETOOLS');
addpath(genpath(root));
fprintf('PIESIM -> %s\n', which('PIESIM'));
try
    evalc('[PDE,uinput] = examples_pde_library_PIESIM_2D(2);');
    opts.plot = 'no'; opts.N = 4; opts.tf = 0.1; opts.dt = 0.01; opts.intScheme = 2;
    evalc('sol = PIESIM(PDE,opts,uinput);');
    fprintf('v5.0 2-D example 2, intScheme 2: ran\n');
catch e
    fprintf('v5.0 2-D example 2, intScheme 2: ERROR %s\n', e.message);
end
try
    opts.intScheme = 1;
    evalc('sol = PIESIM(PDE,opts,uinput);');
    fprintf('v5.0 2-D example 2, intScheme 1 (control): ran\n');
catch e
    fprintf('v5.0 2-D example 2, intScheme 1 (control): ERROR %s\n', e.message);
end
