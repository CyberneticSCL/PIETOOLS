function test2d_inputs(label)
% 2-D PIE input against 2-D PDE input on all 32 examples of examples_pde_library_PIESIM_2D,
% inputs included. The PDE path runs first; a copy of PIESIM_initial_setup (capture/, the
% live file plus one assignin line) records the initial conditions and inputs it hands to the
% discretization: fundamental-state initial conditions, corner values as extra inputs, spatial
% parts differentiated. The PIE path then gets the same PIE (converted from the PDE that
% PIESIM_input_check returns, as PIESIM does) with those initial conditions and inputs as sym.
root = 'C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS';
addpath(genpath(root));
addpath(fullfile(pwd,'capture'));
w = strrep(which('PIESIM_initial_setup'),'\','/');
assert(contains(w,'/capture/'),'PIESIM_initial_setup resolves to %s',w);
w2 = strrep(which('PIESIM_input_check'),'\','/');
assert(strcmpi(w2,[root '/PIESIM/PIESIM_routines/PIESIM_Setup/PIESIM_input_check.m']),'input_check resolves to %s',w2);
fid = fopen([label '.txt'],'w');
fprintf(fid,'%-6s %4s %4s %4s | %-10s %-10s %-10s %-10s | %s\n','ex','nw','nw0','nu','primary','timedep','observed','regulated','max |x|');
opts0 = struct('plot','no','N',[6 5],'tf',0.02,'dt',0.002,'intScheme',1);
worst = 0;
for ex = 1:32
    try
        evalc('[PDE,uinput] = examples_pde_library_PIESIM_2D(ex);');
        % PDE path, with capture of the processed initial conditions and inputs
        solP = [];  evalc('[solP,gP] = PIESIM(PDE,opts0,uinput);');
        CU = evalin('base','CAPTURE_UINPUT');  CP = evalin('base','CAPTURE_PSIZE');
        % the PIE that PIESIM builds from the PDE
        evalc('[oP,uP] = PIESIM_options_check({PDE,opts0,uinput});');
        evalc('[PDEi,~,~,~] = PIESIM_input_check(PDE,uP,oP);');
        evalc('PIE = convert_PIETOOLS_PDE(PDEi,''pie'');');
        % inputs of the PIE: finite-dimensional ones (corner values included) as they are,
        % separable distributed ones as temporal times spatial part, the others whole
        uI = struct('ic',CU.ic);
        uI.w = mkin(CU,'w','wspace','wsep',CP.nw,CP.nw0);
        uI.u = mkin(CU,'u','uspace','usep',CP.nu,CP.nu0);
        if isempty(uI.w), uI = rmfield(uI,'w'); end
        if isempty(uI.u), uI = rmfield(uI,'u'); end
        solI = [];  evalc('[solI,gI] = PIESIM(PIE,opts0,uI);');
        [dp,m1] = cdiff(solP.final.primary,solI.final.primary);
        dt = NaN;  m2 = 0;
        if isfield(solP,'timedep') && isfield(solI,'timedep')
            [dt,m2] = cdiff(solP.timedep.primary,solI.timedep.primary);
        end
        [dob,m3] = cdiff(solP.final.observed,solI.final.observed);
        [drg,m4] = cdiff(solP.final.regulated,solI.final.regulated);
        m = max([m1 m2 m3 m4 1]);
        worst = max([worst, [dp dt dob drg]/m]);
        fprintf(fid,'%-6d %4d %4d %4d | %-10.3g %-10.3g %-10.3g %-10.3g | %.3g%s\n', ex, CP.nw, CP.nw0, CP.nu, dp, dt, dob, drg, m, ...
            repmat('  grids differ',1,~isequal(gP,gI)));
    catch e
        fprintf(fid,'%-6d ERROR %s | at %s line %d\n', ex, strrep(e.message,newline,' '), e.stack(1).name, e.stack(1).line);
    end
end
fprintf(fid,'worst difference relative to max |x|: %.3g\n', worst);
fclose(fid);
end

function c = mkin(CU,f,fs,fsep,n,n0)
% inputs of the PIE path from the processed inputs of the PDE path
c = {};
if n==0 || ~isfield(CU,f), return; end
for k = 1:n
    v = CU.(f){k};
    if k<=n0 || ~CU.(fsep){k}
        c{k} = sym(v);                                   %#ok<AGROW>
    else
        c{k} = sym(v)*CU.(fs){k};                        %#ok<AGROW>
    end
end
end

function [d,m] = cdiff(A,B)
% max |A-B| over the arrays of two cells (Inf if the sizes differ), and max |A|
d = 0;  m = 0;
if ~iscell(A), A = {A}; B = {B}; end
if numel(A)~=numel(B), d = Inf; return; end
for k = 1:numel(A)
    a = A{k};  b = B{k};
    if ~isequal(size(a),size(b)), d = Inf; return; end
    if ~isempty(a), d = max(d,max(abs(a(:)-b(:))));  m = max(m,max(abs(a(:)))); end
end
end
