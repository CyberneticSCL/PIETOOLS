% Does PIESIM at HEAD accept the 2025 initial-condition layout uinput.ic.PDE?
% Read-only: adds the main checkout to the path, writes nothing there.
root = 'C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS';
addpath(genpath(root));
fprintf('PIESIM resolves to: %s\n', which('PIESIM'));
[PDE,uinput] = examples_pde_library_PIESIM_1D(1);
opts.plot = 'no'; opts.N = 8; opts.tf = 0.1; opts.dt = 0.01;
% Control: the library input as given (single list uinput.ic)
try
    evalc('[sol,grid] = PIESIM(PDE,opts,uinput);');
    fprintf('control (uinput.ic list): ok, class(grid) = %s, size %s, fields of final: %s\n', ...
        class(grid), mat2str(size(grid)), strjoin(fieldnames(sol.final)',','));
catch e
    fprintf('control: ERROR %s\n', e.message);
end
% 2025 layout: uinput.ic.PDE holding the same expressions
u25 = uinput; ic = u25.ic; u25 = rmfield(u25,'ic'); u25.ic.PDE = ic;
try
    evalc('sol25 = PIESIM(PDE,opts,u25);');
    fprintf('2025 layout uinput.ic.PDE: ran\n');
catch e
    fprintf('2025 layout uinput.ic.PDE: ERROR %s\n', e.message);
end
% 2025 call with ndiff as a fourth argument (PDE input)
try
    evalc('sol4 = PIESIM(PDE,opts,uinput,[0 1]);');
    fprintf('four arguments: ran\n');
catch e
    fprintf('four arguments: ERROR %s\n', e.message);
end
