function sd_convert(P, out)
% SD_CONVERT(P,OUT) writes, for every example of the PIESIM libraries of tree P (41 1D, 32 2D),
% OUT/<d>D_exNN.mat holding PDE and uinput with every sym replaced by a core-MATLAB form, as a
% user without the Symbolic Math Toolbox would write them:
%   ic        cell, one entry per state: double, or matlabFunction handle of x (1D; 2D state of
%             x only), y (2D state of y only) or (x,y) (2D state of x and y);
%   w, u      cell: double (constant or samples) kept; a sym in st alone -> handle of t (its
%             derivative then by central differences in PIESIM); an input that depends on
%             space is not converted and the example is marked 'spatial input';
%   Bpw_nonpol (PDE.B21_nonpol, PDE.PDE.Bpw_nonpol) -> cell of doubles and handles of x;
%   exact     removed (it serves only the plots).
% Needs the Symbolic Math Toolbox. One line per example in OUT/convert.tsv.
sd_setup_path(P, false);
if ~exist(out,'dir'), mkdir(out); end
fid = fopen(fullfile(out,'convert.tsv'),'w');
fprintf(fid,'dim\texample\tformat\tstatus\tnote\n');
for d = 1:2
    nex = 41*(d==1) + 32*(d==2);
    for ex = 1:nex
        note = '';  status = 'ok';  fmt = '';
        try
            clear stateNameGenerator
            if d==1, [PDE,uinput] = examples_pde_library_PIESIM_1D(ex);
            else,    [PDE,uinput] = examples_pde_library_PIESIM_2D(ex); end
            close all force
            fmt = class(PDE); if isstruct(PDE), fmt = 'struct'; end
            [types, wtypes, utypes] = state_types(PDE, d);
            [uinput, note] = convert_uinput(uinput, types, wtypes, utypes, d);
            [PDE, n2] = convert_nonpol(PDE);  note = strtrim([note ' ' n2]);
            if contains(note,'spatial input'), status = 'skipped'; end
            if has_sym(PDE) || has_sym(uinput), status = 'skipped'; note = strtrim([note ' sym left']); end
            if strcmp(status,'ok')
                save(fullfile(out,sprintf('%dD_ex%02d.mat',d,ex)),'PDE','uinput','note','-v7');
            end
        catch err
            status = 'error';  note = regexprep(err.message,'\s+',' ');
        end
        fprintf(fid,'%d\t%d\t%s\t%s\t%s\n', d, ex, fmt, status, note);
        fprintf('%dD ex %02d: %s %s\n', d, ex, status, note);
    end
end
fclose(fid);
end

function [types, wtypes, utypes] = state_types(PDE, d)
% Per scalar state (input), in the order of uinput.ic (w, u): 0 finite-dimensional, 1 x only,
% 2 y only, 3 x and y. Formats checked in the order of PIESIM_options_check.
wtypes = [];  utypes = [];
if isstruct(PDE) && (isfield(PDE,'no') || isfield(PDE,'n0') || isfield(PDE,'n1') || isfield(PDE,'n2'))
    no = 0; if isfield(PDE,'no'), no = PDE.no; elseif isfield(PDE,'nx'), no = PDE.nx; end
    ns = 0; for f = {'n0','n1','n2'}, if isfield(PDE,f{1}), ns = ns + PDE.(f{1}); end, end
    types = [zeros(1,no), ones(1,ns)];                               % batch: ODE states first
elseif isstruct(PDE) && (isfield(PDE,'n') || isfield(PDE,'ODE') || isfield(PDE,'PDE'))
    no = 0; if isfield(PDE.n,'nx'), no = PDE.n.nx; end
    types = [zeros(1,no), ones(1,sum(PDE.n.n_pde))];                 % legacy terms
else
    if ~isa(PDE,'pde_struct'), PDE = pde_struct(PDE); end
    P2 = initialize(PDE);
    types = tab_types(P2.x_tab, d);  wtypes = tab_types(P2.w_tab, d);  utypes = tab_types(P2.u_tab, d);
end
end

function ty = tab_types(tab, d)
if isempty(tab), ty = []; return, end
if d==1, t = tab(:,3); else, t = tab(:,3) + 2*tab(:,4); end
ty = repelem(t(:)', tab(:,2)');
end

function [u, note] = convert_uinput(u, types, wtypes, utypes, d)
note = '';
sx = sym('sx'); sy = sym('sy'); st = sym('st');
if isfield(u,'exact'), u = rmfield(u,'exact'); end
if isfield(u,'ic')
    ic = u.ic;  if ~iscell(ic), ic = num2cell(ic); end
    for k = 1:numel(ic)
        e = ic{k};
        if isa(e,'sym')
            v = symvar(e);
            if isempty(v), ic{k} = double(e);
            elseif d==1, ic{k} = matlabFunction(e,'Vars',{sx});
            else
                ty = 3; if k<=numel(types), ty = types(k); end
                if ty==1, ic{k} = matlabFunction(e,'Vars',{sx});
                elseif ty==2, ic{k} = matlabFunction(e,'Vars',{sy});
                else, ic{k} = matlabFunction(e,'Vars',{sx,sy}); end
            end
        end
    end
    u.ic = ic;
end
for f = {'w','u'}
    if ~isfield(u,f{1}), continue, end
    v = u.(f{1});  if ~iscell(v), if isa(v,'sym') || size(v,1)==1, v = num2cell(v); else, v = {v}; end, end
    if strcmp(f{1},'w'), ty = wtypes; else, ty = utypes; end
    sp = cell(1,numel(v));
    for k = 1:numel(v)
        e = v{k};
        if isa(e,'sym')
            s = symvar(e);
            if isempty(s), v{k} = double(e);
            elseif all(ismember(s, st)), v{k} = matlabFunction(e,'Vars',{st});
            else
                % separable: e = (product of the factors in st) * (spatial part), as
                % PIESIM_disturbance_check splits it; else not convertible
                split = cell2sym(children(e));  tp = prod(split(has(split,st)));
                if isempty(tp), tp = sym(1); end
                xs = simplify(e/tp);
                if has(tp,sx) || has(tp,sy) || has(xs,st)
                    note = 'non-separable spatial input';  continue
                end
                if isempty(symvar(tp)), v{k} = double(tp); else, v{k} = matlabFunction(tp,'Vars',{st}); end
                tk = 3; if k<=numel(ty), tk = ty(k); end
                if d==1 || tk==1, sp{k} = matlabFunction(xs,'Vars',{sx});
                elseif tk==2, sp{k} = matlabFunction(xs,'Vars',{sy});
                else, sp{k} = matlabFunction(xs,'Vars',{sx,sy}); end
                note = strtrim([note ' ' f{1} 'space']);
            end
        end
    end
    u.(f{1}) = v;
    if any(~cellfun(@isempty,sp)), u.([f{1} 'space']) = sp; end
end
end

function [PDE, note] = convert_nonpol(PDE)
note = '';
sx = sym('sx');
if isstruct(PDE) && isfield(PDE,'B21_nonpol')
    PDE.B21_nonpol = conv_mat(PDE.B21_nonpol, sx);  note = 'B21_nonpol';
end
if isstruct(PDE) && isfield(PDE,'PDE') && isstruct(PDE.PDE) && isfield(PDE.PDE,'Bpw_nonpol')
    PDE.PDE.Bpw_nonpol = conv_mat(PDE.PDE.Bpw_nonpol, sx);  note = 'Bpw_nonpol';
end
end

function C = conv_mat(M, sx)
C = cell(size(M));
for k = 1:numel(M)
    if isempty(symvar(M(k))), C{k} = double(M(k)); else, C{k} = matlabFunction(M(k),'Vars',{sx}); end
end
end

function tf = has_sym(x)
% True if x holds a sym anywhere (struct fields, cells)
tf = false;
if isa(x,'sym'), tf = true;
elseif iscell(x), tf = any(cellfun(@has_sym, x(:)));
elseif isstruct(x)
    for k = 1:numel(x)
        fn = fieldnames(x(k));
        for j = 1:numel(fn), if has_sym(x(k).(fn{j})), tf = true; return, end, end
    end
end
end
