function test1d_run(label, useHead)
% PIESIM on the PIEs of the 41 examples of examples_pde_library_PIESIM_1D, with nonzero
% initial conditions and the signal 'sin' for every input; saves the solutions.
% useHead = true puts the HEAD PIESIM_input_check (headfile/) first on the path.
root = 'C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS';
addpath(genpath(root));
if useHead, addpath(fullfile(pwd,'headfile')); end
w = strrep(which('PIESIM_input_check'),'\','/');
assert(contains(w,'/headfile/')==useHead, 'PIESIM_input_check resolves to %s', w);
syms sx
opts = struct('plot','no','N',8,'tf',0.05,'dt',0.005,'dist','sin','control','sin');
R = struct();
for ex = 1:41
    f = sprintf('e%d',ex);
    try
        evalc('[PDE,~] = examples_pde_library_PIESIM_1D(ex);');
        evalc('PIE = convert_PIETOOLS_PDE(PDE,''pie'');');
        Pk = pie2piesim(PIE);
        n0 = Pk.T.dim(1,1);  nL = Pk.T.dim(2,1);
        u = struct('ic',[sym(ones(1,n0)), repmat(sin(pi*sx),1,nL)]);
        s = []; g = [];
        evalc('[s,g] = PIESIM(PIE,opts,u);');
        R.(f) = struct('s',s,'g',g,'info',[n0 nL sum(Pk.Tw.dim(:,2)) sum(Pk.Tu.dim(:,2))]);
    catch e
        R.(f) = struct('err',sprintf('%s | at %s line %d',e.message,e.stack(1).name,e.stack(1).line));
    end
end
save([label '.mat'],'R','w');
end
