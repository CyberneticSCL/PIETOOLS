% HEAD: 2-D plot at tf = 0 with BDF, example with an ODE state (2-D library example 10)
root = 'C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS';
addpath(genpath(root));
fprintf('PIESIM -> %s\n', which('PIESIM'));
set(0,'DefaultFigureVisible','off');
evalc('[PDE,uinput] = examples_pde_library_PIESIM_2D(10);');
for pl = {'no','yes'}
    try
        opts = struct('plot',pl{1},'N',4,'tf',0,'dt',0.01,'intScheme',1);
        evalc('sol = PIESIM(PDE,opts,uinput);');
        fprintf('HEAD 2-D example 10, tf 0, plot %s: ran\n', pl{1});
    catch e
        fprintf('HEAD 2-D example 10, tf 0, plot %s: ERROR %s\n', pl{1}, e.message);
    end
end
