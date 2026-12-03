function sd_cases(P, hide_sym, out, which_cases)
% SD_CASES(P,HIDE_SYM,OUT,WHICH) runs PIESIM of the tree P on hand-built cases, one row per case
% appended to OUT/cases.tsv, solutions to OUT/<case>.mat. HIDE_SYM true removes the Symbolic Math
% Toolbox from the path first; cases whose inputs are sym are then skipped. WHICH: cell of case
% names (default all).
%   Cases (system of DEMO1 unless noted: ODE x, PDE phi = [phi1; phi2] on [0,1], one finite-
%   dimensional disturbance w; N 8, tf 0.3, dt 0.03 as in notb_run.m):
%   d1_double     ic [0.5 0.5 0], w 0                                  (numeric, 2025 manual form)
%   d1_sym        ic [0.5, 0.5-sx, sin(pi sx)], w sin(5t)exp(-t)       (DEMO1 inputs, sym)
%   d1_handle     the same as function handles, ic a cell              (derivative of w: differences)
%   d1_pair       the same, w as {w, dw/dt}                            (exact derivative)
%   d1_poly_sym   ic [0.5, 0.5-sx, sx^2(1-sx)], w 1-t+t^2              (sym polynomials)
%   d1_poly       the same as 'polynomial' objects (pvar s, t)
%   d1_samples    ic [0.5 0.5 0], w [t; sin(5t)exp(-t)], 31 samples
%   d1_dist_sin   no w, opts.dist = 'sin';  d1_dist_sinc  opts.dist = 'sinc'
%   d1_int2_sym, d1_int2_handle   d1_sym, d1_handle with opts.intScheme = 2
%   bc_sym, bc_handle, bc_pair   heat equation, x(0) = w: sym, handle, {w, dw/dt}; ic sin(pi s/2)
%   d9_sym, d9_handle   system of DEMO9 (2D), ic 0, w = 20 sin(pi t) exp(-t/2), N 8, tf 0.2
%   pie_sym, pie_handle  PIE of the heat equation of bc_*, passed as a PIE
%   dde_sym, dde_handle, dde_poly   DDE of the manual (Sec. 6.4.4), w = -4t-4: sym, handle, polynomial
if nargin<4 || isempty(which_cases)
    which_cases = {'d1_double','d1_sym','d1_handle','d1_pair','d1_poly_sym','d1_poly','d1_samples', ...
        'd1_dist_sin','d1_dist_sinc','d1_int2_sym','d1_int2_handle','bc_sym','bc_handle','bc_pair', ...
        'd9_sym','d9_handle','pie_sym','pie_handle','dde_sym','dde_handle','dde_poly'};
end
setup(P, hide_sym);
set(groot,'DefaultFigureVisible','off');
if ~exist(out,'dir'), mkdir(out); end
tsv = fullfile(out,'cases.tsv');
if ~exist(tsv,'file')
    fid = fopen(tsv,'w'); fprintf(fid,'tree\tsymbolic\tcase\tstatus\tseconds\tframe\tmessage\n'); fclose(fid);
end
tree = 'proto'; if contains(P,'head'), tree = 'head'; end
for k = 1:numel(which_cases)
    c = which_cases{k};
    if hide_sym && (endsWith(c,'_sym') || contains(c,'_sym_'))
        continue
    end
    fprintf('\n===== BEGIN %s (%s, symbolic %d) %s\n', c, tree, ~hide_sym, char(datetime('now')));
    status = 'PASS'; frame = ''; msg = ''; solution = []; grid = []; t = tic;
    try
        [sys, opts, uinput] = build_case(c);
        [solution, grid] = PIESIM(sys, opts, uinput);
    catch err
        status = 'FAIL';
        msg = regexprep(err.message,'\s+',' ');
        st = err.stack; i = find(contains(lower({st.file}),'pietools'),1);
        if ~isempty(i), [~,fn] = fileparts(st(i).file); frame = sprintf('%s:%d',fn,st(i).line); end
    end
    sec = toc(t);
    save(fullfile(out,sprintf('%s_%s_sym%d.mat',c,tree,~hide_sym)),'solution','grid','status','msg','-v7');
    fid = fopen(tsv,'a'); fprintf(fid,'%s\t%d\t%s\t%s\t%.2f\t%s\t%s\n',tree,~hide_sym,c,status,sec,frame,msg); fclose(fid);
    fprintf('===== END %s: %s %.2f s %s %s\n', c, status, sec, frame, msg);
    close all force
end
end

function setup(P, hide_sym)
sd_setup_path(P, hide_sym);
end

function [sys, opts, uinput] = build_case(c)
clear stateNameGenerator
opts = struct('plot','no','N',8,'tf',0.3,'dt',0.03,'intScheme',1,'Norder',2,'ifexact',false);
uinput = struct();
if startsWith(c,'d1_')
    pvar t s
    x = pde_var('state',1,[],[]);   phi = pde_var('state',2,s,[0,1]);
    w = pde_var('input',1);         r = pde_var('output',1);
    cc = 1;  b = .01;
    eq_dyn = [diff(x,t,1)==-x
              diff(phi,t,1)==[0 1; cc 0]*diff(phi,s,1)+[0;s]*w+[0 0;0 -b]*phi];
    eq_out = r==int([1 0]*phi,s,[0,1]);
    bc1 = [0 1]*subs(phi,s,0)==0;   bc2 = [1 0]*subs(phi,s,1)==x;
    sys = [eq_dyn;eq_out;bc1;bc2];
    switch c
        case 'd1_double'
            uinput.ic = [0.5, 0.5, 0];   uinput.w = 0;
        case {'d1_sym','d1_int2_sym'}
            sx = sym('sx'); st = sym('st');
            uinput.ic = [0.5, 0.5-sx, sin(pi*sx)];   uinput.w = sin(5*st)*exp(-st);
        case {'d1_handle','d1_int2_handle'}
            uinput.ic = {0.5, @(x) 0.5-x, @(x) sin(pi*x)};   uinput.w = @(t) sin(5*t).*exp(-t);
        case 'd1_pair'
            uinput.ic = {0.5, @(x) 0.5-x, @(x) sin(pi*x)};
            uinput.w = {{@(t) sin(5*t).*exp(-t), @(t) (5*cos(5*t)-sin(5*t)).*exp(-t)}};
        case 'd1_poly_sym'
            sx = sym('sx'); st = sym('st');
            uinput.ic = [0.5, 0.5-sx, sx^2*(1-sx)];   uinput.w = 1-st+st^2;
        case 'd1_poly'
            uinput.ic = {0.5, 0.5-s, s^2*(1-s)};   uinput.w = 1-t+t^2;
        case 'd1_int2_samples'
            tt = linspace(0,0.3,31);
            uinput.ic = [0.5, 0.5, 0];   uinput.w = [tt; sin(5*tt).*exp(-tt)];
        case 'd1_samples'
            tt = linspace(0,0.3,31);
            uinput.ic = [0.5, 0.5, 0];   uinput.w = [tt; sin(5*tt).*exp(-tt)];
        case 'd1_dist_sin'
            uinput.ic = [0.5, 0.5, 0];   opts.dist = 'sin';
        case 'd1_dist_sinc'
            uinput.ic = [0.5, 0.5, 0];   opts.dist = 'sinc';
    end
    if contains(c,'int2'), opts.intScheme = 2; end
elseif startsWith(c,'bc_') || startsWith(c,'pie_')
    pvar t s
    x = pde_var('state',1,s,[0,1]);   w = pde_var('input',1);
    sys = [diff(x,t)==diff(x,s,2);  subs(x,s,0)==w;  subs(x,s,1)==0];
    if endsWith(c,'_sym')
        sx = sym('sx'); st = sym('st');
        uinput.ic = sin(pi*sx/2);   uinput.w = sin(5*st)*exp(-st);
    elseif endsWith(c,'_pair')
        uinput.ic = {@(x) sin(pi*x/2)};
        uinput.w = {{@(t) sin(5*t).*exp(-t), @(t) (5*cos(5*t)-sin(5*t)).*exp(-t)}};
    else
        uinput.ic = {@(x) sin(pi*x/2)};   uinput.w = @(t) sin(5*t).*exp(-t);
    end
    opts.N = 12; opts.tf = 0.2; opts.dt = 1e-3;
    if startsWith(c,'pie_')
        sys = convert(sys,'pie');
        % ic of the PIE state (the fundamental state d^2x/ds^2): -(pi/2)^2 sin(pi s/2)
        if endsWith(c,'_sym'), uinput.ic = -(pi/2)^2*sin(pi*sym('sx')/2);
        else, uinput.ic = {@(x) -(pi/2)^2*sin(pi*x/2)}; end
    end
elseif startsWith(c,'dde_')
    % DDE of the manual, Section 6.4.4 (snippet Ch6): ic [1,1], w = -4t-4, u = 0
    sys = struct();
    sys.A0 = [-1 2;0 1];      sys.Ai{1} = [.6 -.4; 0 0];
    sys.Ai{2} = [0 0; 0 -.5]; sys.B1 = [1;1];
    sys.B2 = [0;1];           sys.C1 = [1 0;0 1;0 0];
    sys.D12 = [0;0;.1];       sys.tau = [1,2];
    uinput.ic = [1,1];  uinput.u = 0;
    if endsWith(c,'_sym'), st = sym('st'); uinput.w = -4*st-4;
    elseif endsWith(c,'_poly'), pvar t; uinput.w = -4*t-4;
    else, uinput.w = @(t) -4*t-4; end
    opts.N = 8; opts.tf = 1; opts.dt = 1e-3;
elseif startsWith(c,'d9_')
    pvar s1 s2 t
    a = 0; b = 1; cc = 0; d = 1;
    x = pde_var('state',[s1;s2],[a,b;cc,d]);
    w = pde_var('in');   z = pde_var('out');
    lam = 5;
    sys = [diff(x,t)==diff(x,s1,2)+diff(x,s2,2)+lam*x+w;
           z==int(x,[s1;s2],[a,b;cc,d]);
           subs(x,s1,a)==0;  subs(x,s1,b)==0;  subs(x,s2,cc)==0;  subs(diff(x,s2),s2,d)==0];
    uinput.ic = 0;
    if endsWith(c,'_sym'), st = sym('st'); uinput.w = 20*sin(pi*st)*exp(-st/2);
    else, uinput.w = @(t) 20*sin(pi*t).*exp(-t/2); end
    opts.tf = 0.2; opts.dt = 0.01;
end
end
