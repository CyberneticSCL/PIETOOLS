function lf_measure(P, outfile, hide)
% LF_MEASURE(P,OUTFILE,HIDE) records, for the PIETOOLS tree P, the 1-D H2 witness of pie_witness on
% five PIEs and the PIESIM solutions of a heat equation with sampled inputs [t; values] (w at the
% boundary, u at the boundary, w in the domain), and saves them as the struct R in OUTFILE.
%   HIDE = false  full path; also compares lyap with sylvester and fnder with the coefficient
%                 derivative, on matrices and splines alone;
%   HIDE = true   every product but MATLAB and the Symbolic Math Toolbox (PIESIM needs it) off
%                 the path.
setup_path(P);
R = struct('hide',hide,'when',char(datetime('now')));
if hide
    hide_products(["matlab","local","shared","symbolic"]);
else
    R.direct = direct_checks();
end
fprintf('lyap: "%s"\nfnder: "%s"\nsylvester: "%s"\n', which('lyap'), which('fnder'), which('sylvester'));
[names, pies] = h2_pies();
for i = 1:numel(names)
    W = pie_witness(pies{i},'h2',struct('N_cheb',24));
    R.h2(i) = struct('name',names{i},'ok',W.ok,'h2',W.h2,'note',W.note);
    fprintf('h2  %-10s ok %d  h2 %.15g  note "%s"\n', names{i}, W.ok, W.h2, W.note);
end
cases = {'w boundary','u boundary','w domain'};
for i = 1:numel(cases)
    [ok, sol, msg] = piesim_case(cases{i});
    R.sim(i) = struct('name',cases{i},'ok',ok,'sol',sol,'msg',msg);
    fprintf('sim %-11s ok %d  %s\n', cases{i}, ok, msg);
end
save(outfile,'R');
end

function D = direct_checks()
% lyap(A,Q) against sylvester(A,A',-Q): stable A, then A with lambda_i + lambda_j = 0;
% fnder(pp) against the derivative from the coefficients, and against a central difference
rng(1);  D = struct();
for n = [25 100 400]
    A = randn(n)/sqrt(n) - 1.5*eye(n);  B = randn(n,2);  Q = B*B';
    X1 = lyap(A,Q);  X2 = sylvester(A,A',-Q);
    rs = @(X) norm(A*X + X*A' + Q,'fro')/norm(Q,'fro');
    fprintf('n %4d: |Xl-Xs|/|Xl| %.2e, residual lyap %.2e sylvester %.2e, |Xs-Xs''|/|Xs| %.2e\n', ...
        n, norm(X1-X2,'fro')/norm(X1,'fro'), rs(X1), rs(X2), norm(X2-X2','fro')/norm(X2,'fro'));
end
S = {[0 1; -1 0], diag([1 -1]), [2 0; 0 -2+1e-13]};
for k = 1:numel(S)
    A = S{k};  Q = eye(2);
    fprintf('singular case %d: lyap -> %s\n                 sylvester -> %s\n', k, ...
        try_solve(@() lyap(A,Q)), try_solve(@() sylvester(A,A',-Q)));
end
for np = [2 3 4 21]
    x = sort(rand(1,np));  y = randn(1,np);  pp = spline(x,y);
    d1 = fnder(pp);
    d2 = mkpp(pp.breaks, pp.coefs(:,1:end-1).*(pp.order-1:-1:1));
    tq = linspace(x(1),x(end),1001);  h = 1e-6;  ti = tq(2:end-1);
    fd = (ppval(pp,ti+h) - ppval(pp,ti-h))/(2*h);
    fprintf(['np %2d order %d: coefs equal %d, max|coef diff| %.2e, max|value diff| %.2e, ' ...
             'max|d2 - central difference| %.2e\n'], np, pp.order, isequal(d1.coefs,d2.coefs), ...
        max(abs(d1.coefs(:)-d2.coefs(:))), max(abs(ppval(d1,tq)-ppval(d2,tq))), max(abs(ppval(d2,ti)-fd)));
end
end

function s = try_solve(fh)
% Outcome of FH: the error, or the warning and the largest entry of the solution
lastwarn('');
try
    X = fh();
    [wm, wid] = lastwarn;
    if isempty(wm), s = 'no warning';  else, s = sprintf('warning %s: %s', wid, wm);  end
    s = sprintf('%s; max|X| %.3g', s, max(abs(X(:))));
catch err
    s = sprintf('error %s: %s', err.identifier, err.message);
end
end

function [names, pies] = h2_pies()
% Five 1-D PIEs with Tw = 0: DEMO8, heat, DEMO1, reaction-diffusion, unstable reaction-diffusion
pvar s t
names = {};  pies = {};
clear stateNameGenerator
x = pde_var('state',s,[0,1]);  w = pde_var('input',1);  z = pde_var('output',1);
pies{end+1} = convert([diff(x,t,1)==diff(x,s,1)+(s-s^2)*w; z==int(x,s,[0,1]); subs(x,s,1)==0],'pie');
names{end+1} = 'demo8';
clear stateNameGenerator
x = pde_var('state',1,s,[0,1]);  w = pde_var('input',1);  z = pde_var('output',1);
pies{end+1} = convert([diff(x,t)==diff(x,s,2)+w; z==int(x,s,[0,1]); subs(x,s,0)==0; subs(x,s,1)==0],'pie');
names{end+1} = 'heat';
clear stateNameGenerator
x = pde_var('state',1,[],[]);  phi = pde_var('state',2,s,[0,1]);
w = pde_var('input',1);  r = pde_var('output',1);
pies{end+1} = convert([diff(x,t,1)==-x; diff(phi,t,1)==[0 1; 1 0]*diff(phi,s,1)+[0;s]*w+[0 0;0 -.01]*phi; ...
                       r==int([1 0]*phi,s,[0,1]); [0 1]*subs(phi,s,0)==0; [1 0]*subs(phi,s,1)==x],'pie');
names{end+1} = 'demo1';
clear stateNameGenerator
x = pde_var('state',1,s,[0,1]);  w = pde_var('input',1);  z = pde_var('output',1);
pies{end+1} = convert([diff(x,t)==diff(x,s,2)+5*x+s*w; z==int(x,s,[0,1]); subs(x,s,0)==0; ...
                       subs(diff(x,s),s,1)==0],'pie');
names{end+1} = 'reaction';
clear stateNameGenerator
x = pde_var('state',1,s,[0,1]);  w = pde_var('input',1);  z = pde_var('output',1);
pies{end+1} = convert([diff(x,t)==diff(x,s,2)+15*x+w; z==int(x,s,[0,1]); subs(x,s,0)==0; subs(x,s,1)==0],'pie');
names{end+1} = 'unstable';
end

function [ok, sol, msg] = piesim_case(c)
% Heat equation on [0,1], zero initial value, sampled input [t; values] at 21 times
clear stateNameGenerator
pvar t s
x = pde_var('state',1,s,[0,1]);
tt = linspace(0,1,21);
switch c
    case 'w boundary'
        w = pde_var('input',1);
        pde = [diff(x,t)==diff(x,s,2);    subs(x,s,0)==w;  subs(x,s,1)==0];
        uinput.w = [tt; sin(tt)];
    case 'u boundary'
        u = pde_var('control',1);
        pde = [diff(x,t)==diff(x,s,2);    subs(x,s,0)==u;  subs(x,s,1)==0];
        uinput.u = [tt; cos(tt)];
    case 'w domain'
        w = pde_var('input',1);
        pde = [diff(x,t)==diff(x,s,2)+w;  subs(x,s,0)==0;  subs(x,s,1)==0];
        uinput.w = [tt; sin(tt)];
end
uinput.ic = 0;
opts.plot = 'no';  opts.N = 8;  opts.tf = 0.2;  opts.dt = 0.01;
ok = true;  msg = '';  sol = [];
try
    sol = PIESIM(pde, opts, uinput);
    sol = sol.timedep;
catch err
    ok = false;  msg = regexprep(err.message,'\s+',' ');
end
end

function hide_products(keep)
% rmpath every entry under matlabroot/toolbox/X for X not in KEEP
tb = lower(fullfile(matlabroot,'toolbox'));
pe = strsplit(path, pathsep);
hide = false(size(pe));
for i = 1:numel(pe)
    lp = lower(pe{i});
    if startsWith(lp, [tb filesep])
        hide(i) = ~ismember(string(regexp(lp(numel(tb)+2:end), '^[^\\/]+', 'match', 'once')), keep);
    end
end
rmpath(strjoin(pe(hide), pathsep));
fprintf('%d path entries hidden\n', nnz(hide));
end

function setup_path(P)
% Saved path (keeps SeDuMi, MOSEK) minus every entry in the repository, plus the tree P without
% cleaning/, orphaned_file/, .claude/
warning('off','MATLAB:rmpath:DirNotFound');
repo = fileparts(P);
pe = strsplit(path, pathsep);
rm = pe(startsWith(lower(pe), lower(repo)));
if ~isempty(rm), rmpath(strjoin(rm, pathsep)); end
old = cd(P);  evalc('pietools_path_update');  cd(old);
pe = strsplit(path, pathsep);
drop = pe(contains(pe,[filesep '.claude']) | startsWith(pe,fullfile(P,'cleaning')) | ...
          startsWith(pe,fullfile(P,'orphaned_file')));
if ~isempty(drop), rmpath(strjoin(drop, pathsep)); end
w = which('pietools_path_update','-all');
assert(numel(w)==1 && startsWith(lower(w{1}),lower(P)), 'path: %s', strjoin(w,' | '));
end
