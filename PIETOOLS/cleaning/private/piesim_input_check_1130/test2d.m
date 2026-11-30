function test2d(label)
% 2-D PIE input against 2-D PDE input, on the 32 examples of examples_pde_library_PIESIM_2D:
% (1) psize and uinput.dom from the PIE branch equal those of the PDE branch;
% (2) where the PIE has no inputs, PIESIM(PIE) with the initial conditions of the
%     fundamental state equals PIESIM(PDE) with those of the primary state.
root = 'C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS';
addpath(genpath(root));
w = strrep(which('PIESIM_input_check'),'\','/');
assert(strcmpi(w,[root '/PIESIM/PIESIM_routines/PIESIM_Setup/PIESIM_input_check.m']),'resolves to %s',w);
fid = fopen([label '.txt'],'w');
syms sx sy st
flds = {'dim','n0','nx','ny','n','nr0','nrx','nry','nr2','no0','nox','noy','no2','N'};
nsim = 0; nsame = 0;
for ex = 1:32
    try
        evalc('[PDE,uinput] = examples_pde_library_PIESIM_2D(ex);');
        opts0 = struct('plot','no','N',[6 5],'tf',0.02,'dt',0.002);
        % PDE branch
        evalc('[oP,uP] = PIESIM_options_check({PDE,opts0,uinput});');
        evalc('[~,uP,~,psP] = PIESIM_input_check(PDE,uP,oP);');
        % PIE branch, on the PIE a user would pass: convert_PIETOOLS_PDE(PDE)
        evalc('PIE = convert_PIETOOLS_PDE(PDE,''pie'');');
        Pk = pie2piesim(PIE);
        evalc('[oI,uI] = PIESIM_options_check({Pk,opts0});');
        evalc('[~,uI,~,psI] = PIESIM_input_check(Pk,uI,oI);');
        bad = {};
        for f = flds
            if ~isequal(psP.(f{1}),psI.(f{1})), bad{end+1} = f{1}; end %#ok<AGROW>
        end
        if ~isequal(uP.dom,uI.dom), bad{end+1} = 'dom'; end %#ok<AGROW>
        if isempty(bad), s1 = 'sizes equal'; else, s1 = ['DIFFER: ' strjoin(bad,',')]; end
        s2 = '';
        if psI.nw==0 && psI.nu==0
            % initial conditions of the fundamental state, in the order of the PIE
            P0 = initialize(PDE);  xt0 = P0.x_tab;  off = cumsum([0;xt0(:,2)]);
            ic = sym(uinput.ic(:)');  icf = sym([]);
            for r = 1:size(Pk.x_tab,1)
                q = find(xt0(:,1)==Pk.x_tab(r,1));
                for e = off(q)+1:off(q+1)
                    icf(end+1) = diff(diff(ic(e),sx,xt0(q,5)),sy,xt0(q,6)); %#ok<AGROW>
                end
            end
            uF = struct('ic',icf);
            evalc('[solP,gP] = PIESIM(PDE,opts0,uinput);');
            evalc('[solI,gI] = PIESIM(PIE,opts0,uF);');
            d = 0;  m = 0;
            for k = 1:4
                A = solP.final.primary{k};  B = solI.final.primary{k};
                if ~isequal(size(A),size(B)), d = Inf; break; end
                if ~isempty(A), d = max(d,max(abs(A(:)-B(:))));  m = max(m,max(abs(A(:)))); end
            end
            nsim = nsim+1;  nsame = nsame + (d<=1e-12*max(m,1));
            s2 = sprintf(' | simulated: max|PDE-PIE| %.3g (max|x| %.3g), grids equal %d', d, m, isequal(gP,gI));
        end
        fprintf(fid,'2D ex %2d: %s%s\n', ex, s1, s2);
    catch e
        fprintf(fid,'2D ex %2d: ERROR %s | at %s line %d\n', ex, strrep(e.message,newline,' '), e.stack(1).name, e.stack(1).line);
    end
end
fprintf(fid,'simulated %d, equal to round-off %d\n', nsim, nsame);
% scalar N for a 2-D PIE becomes [N N]
evalc('[PDE,~] = examples_pde_library_PIESIM_2D(1);');
evalc('PIE = convert_PIETOOLS_PDE(PDE,''pie'');');
o = struct('plot','no','N',6,'tf',0.02,'dt',0.002);
try
    evalc('[sol,g] = PIESIM(PIE,o);');
    fprintf(fid,'scalar N = 6, 2-D PIE: ran, grid sizes %d, %d\n', numel(g{1}), numel(g{2}));
catch e
    fprintf(fid,'scalar N = 6, 2-D PIE: ERROR %s\n', e.message);
end
fclose(fid);
end
