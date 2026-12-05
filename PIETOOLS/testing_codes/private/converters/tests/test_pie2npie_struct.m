function results = test_pie2npie_struct(groups)
% TEST_PIE2NPIE_STRUCT Tests of the conversion of a 'pie_struct' to an
% 'npie_struct' (pie2npie_struct, also through convert(PDE,'nonlinear') for
% a PDE without dynamics), against the 'pie_struct' rather than against the
% routines that build the 'npie_struct'.
%
% Each operator of the 'npie_struct' (T, Tw, Tu, f, K, Kw, Ku, the maps
% pie2pde and pde2pie) is applied to random polynomial arguments (apply_op,
% apply_poly), and compared with the same operator of the 'pie_struct',
% applied block by block (apply_sopvar). Groups:
%   'B'  boundary value problems: 1D, 2D, 3D, periodic, inputs w and u,
%        surplus BCs (rows of K), a static constraint; the rows of T, Tw,
%        Tu are the PDE states, which may differ from the PIE state.
%        convert(BVP,'nonlinear') is checked to be pie2npie_struct of
%        convert(BVP), with its flags and errors;
%   'D'  delayed PDEs, through pie2npie_struct: the variables of the PIE
%        are renamed from those of the PDE (s -> s1, s2), and the maps
%        pie2pde are in the former; 1D, 2D, 3D, periodic, delayed states,
%        inputs, boundary values and outputs; also compared with
%        convert(PDE,'nonlinear'), built independently;
%   'Z'  PDEs whose dynamics cancel (A = 0), periodic included, which are
%        converted as PIEs without dynamics; compared with
%        convert(PDE,'nonlinear');
%   'X'  stability test (PIESOS_stability_global) from the 'pie_struct' and
%        from convert(PDE,'nonlinear'): the same result. Needs an SDP
%        solver.
%
% Run as: results = test_pie2npie_struct;  or  results = test_pie2npie_struct({'D'});
% The groups B, D, Z and X take about 4, 8, 1 and 4 minutes, most of it in
% the conversions (3D) and the solver.
%
% INPUT
% - groups:  (optional) cellstr, the groups to run, from 'B', 'D', 'Z',
%            'X'; all by default;
%
% OUTPUT
% - results: 'struct' array with fields name, passed and message, one
%            element per case.

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - test_pie2npie_struct
%
% Copyright (C) 2026 PIETOOLS Team
%
% This program is free software; you can redistribute it and/or modify
% it under the terms of the GNU General Public License as published by
% the Free Software Foundation; either version 2 of the License, or
% (at your option) any later version.
%
% This program is distributed in the hope that it will be useful,
% but WITHOUT ANY WARRANTY; without even the implied warranty of
% MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
% GNU General Public License for more details.
%
% You should have received a copy of the GNU General Public License
% along with this program; if not, write to the Free Software
% Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA  02111-1307  USA
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% If you modify this code, document all changes carefully and include date
% authorship, and a brief description of modifications
%
% For support, contact M. Peet, Arizona State University at mpeet@asu.edu
% Initial coding DJ - 12/05/2026

if nargin<1 || isempty(groups),  groups = {'B','D','Z','X'};  end
s = polynomial({'s'});  s1 = polynomial({'s1'});  s2 = polynomial({'s2'});  s3 = polynomial({'s3'});  t = polynomial({'t'});
D2 = [0,1;0,1];     D3 = [0,1;0,1;0,1];
R = cell(0,1);
rng(3);
clear('stateNameGenerator');

if ismember('B',groups)
fprintf('\n===== B: boundary value problems =====\n');
x = pde_var(s,[0,1],1);  w = pde_var('in',1);
R{end+1} = check_case('B1 W1, x(0)=w',subs(x,s,0)==w,x,'B');
x = pde_var(s,[0,1],2);
R{end+1} = check_case('B2 W2 Dirichlet',[subs(x,s,0)==0; subs(x,s,1)==0],x,'B');
x = pde_var(s,[0,1],1);
R{end+1} = check_case('B3 W1 periodic',subs(x,s,0)==subs(x,s,1),x,'B');
x = pde_var(s,[0,1],1);  x0 = pde_var();
R{end+1} = check_case('B4 ODE + PDE, x(0)=x0',subs(x,s,0)==x0,x,'B');
x = pde_var([s1;s2],D2,[1;1]);  x0 = pde_var();  x1 = pde_var(s1,[0,1],1);  x2 = pde_var(s2,[0,1],1);
R{end+1} = check_case('B5 2D, integral BCs, ODE + 1D + 2D',[int(x,s1,[0,1])==x2; int(x,s2,[0,1])==x1; int(x1,s1,[0,1])==x0; int(x2,s2,[0,1])==x0],x,'B');
x = pde_var([s1;s2],D2,[1;1]);  x1 = pde_var(s1,[0,1],1);  x2 = pde_var(s2,[0,1],1);  x0 = pde_var();
R{end+1} = check_case('B6 2D, boundary BCs, ODE + 1D + 2D',[subs(x,s1,0)==x2; subs(x,s2,0)==x1; subs(x1,s1,0)==x0; subs(x2,s2,0)==x0],x,'B');
x = pde_var(s,[0,1],1);
R{end+1} = check_case('B7 W1 surplus BC (rows of K)',[subs(x,s,0)==0; subs(x,s,1)==0],x,'B');
x = pde_var([s1;s2],D2,[1;1]);
R{end+1} = check_case('B8 2D, zero-mean BCs',[int(x,s1,[0,1])==0; int(x,s2,[0,1])==0],x,'B');
x = pde_var([s1;s2],D2,[1;1]);
R{end+1} = check_case('B9 2D doubly periodic',[subs(x,s1,0)==subs(x,s1,1); subs(x,s2,0)==subs(x,s2,1)],x,'B');
x = pde_var(s,[0,1],2);
R{end+1} = check_case('B10 W2 periodic',[subs(x,s,0)==subs(x,s,1); subs(diff(x,s),s,0)==subs(diff(x,s),s,1)],x,'B');
x1 = pde_var(s,[0,1],1);  x2 = pde_var(s,[0,1],1);
R{end+1} = check_case('B11 two states on s',[subs(x1,s,0)==subs(x2,s,1); subs(x2,s,0)==0],x2,'B');
x = pde_var(2,s,[0,1],1);
R{end+1} = check_case('B12 2-vector periodic',subs(x,s,0)==subs(x,s,1),x,'B');
x = pde_var(s,[0,1],2);  w = pde_var('in',1);  u = pde_var('control',1);
R{end+1} = check_case('B13 W2, x(0)=w, x_s(1)=u',[subs(x,s,0)==w; subs(diff(x,s),s,1)==u],x,'B');
x1 = pde_var(s,[0,1],1);  x2 = pde_var(s,[0,1],0);
R{end+1} = check_case('B14 static constraint 0=x1_s+x2',[subs(x1,s,0)==0; 0==diff(x1,s)+x2],x1,'B');
x = pde_var([s1;s2;s3],D3,[1;1;1]);
R{end+1} = check_case('B15 3D, x=0 at si=0',[subs(x,s1,0)==0; subs(x,s2,0)==0; subs(x,s3,0)==0],x,'B');
x = pde_var([s1;s2;s3],D3,[1;1;1]);
R{end+1} = check_case('B16 3D triply periodic',[subs(x,s1,0)==subs(x,s1,1); subs(x,s2,0)==subs(x,s2,1); subs(x,s3,0)==subs(x,s3,1)],x,'B');
x = pde_var([s1;s2],D2,[2;2]);
R{end+1} = check_case('B17 2D W22 Dirichlet',[subs(x,s1,0)==0; subs(x,s1,1)==0; subs(x,s2,0)==0; subs(x,s2,1)==0],x,'B');
x = pde_var([s1;s2],D2,[1;1]);  w = pde_var('in',s2,[0,1]);
R{end+1} = check_case('B18 2D, x(0,s2)=w(s2), x(s1,0)=0',[subs(x,s1,0)==w; subs(x,s2,0)==0],x,'B');
x = pde_var(s,[-1,2],2);
R{end+1} = check_case('B19 W2 on [-1,2], Neumann + mean',[subs(diff(x,s),s,-1)==0; int(x,s,[-1,2])==0],x,'B');
% convert(BVP,'nonlinear') is pie2npie_struct(convert(BVP)), so that the
% cases above, which call the latter, cover it.
x = pde_var(s,[0,1],1);  w = pde_var('in',1);  BVP1 = subs(x,s,0)==w;
x = pde_var(s,[0,1],1);  BVP2 = subs(x,s,0)==subs(x,s,1);
x = pde_var([s1;s2],D2,[1;1]);  BVP3 = [int(x,s1,[0,1])==0; int(x,s2,[0,1])==0];
is_ok = true;
for BVP = {BVP1,BVP2,BVP3}
    is_ok = is_ok && isequal(getByteStreamFromArray(convert(BVP{1},{'silent','nonlinear'})),getByteStreamFromArray(pie2npie_struct(convert(BVP{1},'silent'))));
end
R{end+1} = report('B20 convert(BVP,''nonlinear'')',is_ok,'= pie2npie_struct(convert(BVP)), byte for byte (input, periodic, 2D)');
% Flags of convert: the summary is printed unless 'silent', flags may be a
% cellstr or string array, and without 'nonlinear' a 'pie_struct' is returned.
x = pde_var(s,[0,1],2);  BVP = [subs(x,s,0)==0; subs(x,s,1)==0];
P1 = [];  P2 = [];  P3 = [];  P4 = [];      % assigned by evalc
txt1 = evalc('P1 = convert(BVP,''nonlinear'');');
txt2 = evalc('P2 = convert(BVP,{''pie'',''silent'',''nonlinear''});');
txt3 = evalc('P3 = convert(BVP,["silent","nonlinear"]);');
txt4 = evalc('P4 = convert(BVP,''silent'');');
is_ok = isa(P1,'npie_struct') && contains(txt1,'Solving the boundary value problem') && isa(P2,'npie_struct') && isempty(strtrim(txt2))...
            && isa(P3,'npie_struct') && isempty(strtrim(txt3)) && isa(P4,'pie_struct') && isempty(strtrim(txt4));
R{end+1} = report('B21 flags of convert',is_ok,'summary unless ''silent''; cellstr, string flags; pie_struct without ''nonlinear''');
% Unsupported BVPs still give their own error with 'nonlinear'.
x1 = pde_var(s,[0,1],1);  x2 = pde_var(s,[0,1],2);
errs = {'B22 nonlinear BC',     @() convert(subs(x1,s,0)^2==0,{'silent','nonlinear'}),          'onlinear boundary';
        'B23 too few BCs',      @() convert(subs(x2,s,0)==0,{'silent','nonlinear'}),            'number of boundary conditions';
        'B24 trivial BC',       @() convert(subs(x1,s,0)==subs(x1,s,0),{'silent','nonlinear'}), '0=0'};
for k=1:size(errs,1)
    try
        errs{k,2}();
        R{end+1} = report(errs{k,1},false,'no error'); %#ok<AGROW>
    catch ME
        R{end+1} = report(errs{k,1},contains(ME.message,errs{k,3}),ME.message); %#ok<AGROW>
    end
end
end

if ismember('D',groups)
fprintf('\n===== D: delayed PDEs, pie2npie_struct =====\n');
x = pde_var(s,[0,1],1);
R{end+1} = check_case('D1 transport, 0.5 x(t-1)',[diff(x,t)==-diff(x,s)+0.5*subs(x,t,t-1); subs(x,s,0)==0],x,'D');
x = pde_var(s,[0,1],2);
R{end+1} = check_case('D2 heat, -0.5 x(t-0.5)',[diff(x,t)==diff(x,s,2)-0.5*subs(x,t,t-0.5); subs(x,s,0)==0; subs(x,s,1)==0],x,'D');
x = pde_var(s,[0,1],2);
R{end+1} = check_case('D3 heat, two delays',[diff(x,t)==diff(x,s,2)+0.3*subs(x,t,t-1)-0.2*subs(x,t,t-0.5); subs(x,s,0)==0; subs(x,s,1)==0],x,'D');
x = pde_var(s,[0,1],2);  w = pde_var('in');  z = pde_var('out');  y = pde_var('sense');
R{end+1} = check_case('D4 heat, x(0)=w(t-1), outputs',[diff(x,t)==diff(x,s,2); subs(x,s,0)==subs(w,t,t-1); subs(x,s,1)==0; z==int(x,s,[0,1]); y==subs(x,s,1)],x,'D');
x = pde_var(s,[0,1],2);  x0 = pde_var();
R{end+1} = check_case('D5 ODE-PDE, x0(t-1) in PDE',[diff(x0,t)==-x0; diff(x,t)==diff(x,s,2)+subs(x0,t,t-1); subs(x,s,0)==0; subs(x,s,1)==0],x,'D');
x0 = pde_var();
R{end+1} = check_case('D6 DDE x0''=-2x0+x0(t-1)',diff(x0,t)==-2*x0+subs(x0,t,t-1),x0,'D');
x = pde_var([s1;s2],D2,[2;2]);
R{end+1} = check_case('D7 2D heat, -0.5 x(t-1)',[diff(x,t)==diff(x,s1,2)+diff(x,s2,2)-0.5*subs(x,t,t-1); subs(x,s1,0)==0; subs(x,s1,1)==0; subs(x,s2,0)==0; subs(x,s2,1)==0],x,'D');
x = pde_var(s,[0,1],2);  u = pde_var('control');
R{end+1} = check_case('D8 heat, u(t-1) in PDE',[diff(x,t)==diff(x,s,2)+subs(u,t,t-1); subs(x,s,0)==0; subs(x,s,1)==0],x,'D');
x = pde_var([s1;s2],D2,[2;2]);  w = pde_var('in');  z = pde_var('out');  y = pde_var('sense');
R{end+1} = check_case('D9 2D heat, x(t-1), w, z, y',[diff(x,t)==diff(x,s1,2)+diff(x,s2,2)-0.5*subs(x,t,t-1)+w; subs(x,s1,0)==0; subs(x,s1,1)==0; subs(x,s2,0)==0; subs(x,s2,1)==0;
    z==int(int(x,s1,[0,1]),s2,[0,1]); y==int(subs(diff(x,s1),s1,1),s2,[0,1])],x,'D');
x = pde_var([s1;s2],D2,[2;2]);  u = pde_var('control');
R{end+1} = check_case('D10 2D heat, u(t-1) in PDE',[diff(x,t)==diff(x,s1,2)+diff(x,s2,2)+subs(u,t,t-1); subs(x,s1,0)==0; subs(x,s1,1)==0; subs(x,s2,0)==0; subs(x,s2,1)==0],x,'D');
x = pde_var([s1;s2],D2,[2;2]);  w = pde_var('in');
R{end+1} = check_case('D11 2D heat, x(0,s2)=w(t-1)',[diff(x,t)==diff(x,s1,2)+diff(x,s2,2); subs(x,s1,0)==subs(w,t,t-1); subs(x,s1,1)==0; subs(diff(x,s2),s2,0)==0; subs(diff(x,s2),s2,1)==0],x,'D');
x = pde_var(s,[0,1],2);
R{end+1} = check_case('D12 heat periodic, x(t-1)',[diff(x,t)==diff(x,s,2)-x-0.5*subs(x,t,t-1); subs(x,s,0)==subs(x,s,1); subs(diff(x,s),s,0)==subs(diff(x,s),s,1)],x,'D');
x = pde_var([s1;s2;s3],D3,[1;1;1]);
R{end+1} = check_case('D13 3D transport, x(t-1)',[diff(x,t)==-diff(x,s1)-diff(x,s2)-diff(x,s3)+0.5*subs(x,t,t-1); subs(x,s1,0)==0; subs(x,s2,0)==0; subs(x,s3,0)==0],x,'D');
x = pde_var(s,[0,1],2);  x0 = pde_var();
R{end+1} = check_case('D14 ODE-PDE, x(1,t-1) in ODE',[diff(x0,t)==-x0+0.5*subs(subs(x,t,t-1),s,1); diff(x,t)==diff(x,s,2)+x0; subs(x,s,0)==0; subs(diff(x,s),s,1)==0],x,'D');
x = pde_var(s,[0,1],2);  x0 = pde_var();  z = pde_var('out');  y = pde_var('sense');
R{end+1} = check_case('D15 delayed outputs',[diff(x0,t)==-x0; diff(x,t)==diff(x,s,2); subs(x,s,0)==x0; subs(diff(x,s),s,1)==0; z==subs(x0,t,t-1); y==subs(subs(x,s,1),t,t-0.5)],x,'D');
x = pde_var(s,[0,1],2);
R{end+1} = check_case('D16 x(0)=0.5 x(1,t-1)',[diff(x,t)==diff(x,s,2); subs(x,s,0)==0.5*subs(subs(x,t,t-1),s,1); subs(diff(x,s),s,1)==0],x,'D');
end

if ismember('Z',groups)
fprintf('\n===== Z: dynamics that cancel (A = 0), pie2npie_struct =====\n');
x = pde_var(s,[0,1],2);
R{end+1} = check_case('Z1 x_t=x_ss-x_ss, Dirichlet',[diff(x,t)==diff(x,s,2)-diff(x,s,2); subs(x,s,0)==0; subs(x,s,1)==0],x,'Z');
x0 = pde_var();
R{end+1} = check_case('Z2 ODE x0''=x0-x0',diff(x0,t)==x0-x0,x0,'Z');
x = pde_var(s,[0,1],2);  x0 = pde_var();
R{end+1} = check_case('Z3 ODE-PDE, x(0)=x0',[diff(x0,t)==x0-x0; diff(x,t)==diff(x,s,2)-diff(x,s,2); subs(x,s,0)==x0; subs(x,s,1)==0],x,'Z');
x = pde_var(s,[0,1],2);
R{end+1} = check_case('Z4 x_t=0*x, periodic',[diff(x,t)==0*x; subs(x,s,0)==subs(x,s,1); subs(diff(x,s),s,0)==subs(diff(x,s),s,1)],x,'Z');
x = pde_var(s,[0,1],2);
R{end+1} = check_case('Z5 x_t=x_ss-x_ss, periodic',[diff(x,t)==diff(x,s,2)-diff(x,s,2); subs(x,s,0)==subs(x,s,1); subs(diff(x,s),s,0)==subs(diff(x,s),s,1)],x,'Z');
x = pde_var(s,[0,1],1);
R{end+1} = check_case('Z6 x_t=x_s-x_s, x(0)=x(1)',[diff(x,t)==diff(x,s)-diff(x,s); subs(x,s,0)==subs(x,s,1)],x,'Z');
end

if ismember('X',groups)
fprintf('\n===== X: stability test from the pie_struct and from convert(PDE,''nonlinear'') =====\n');
x0 = pde_var();
R{end+1} = exec_case('X1 DDE, decay rate 0.1',diff(x0,t)==-2*x0+subs(x0,t,t-1),0.1);
x = pde_var(s,[0,1],2);  x0 = pde_var();
R{end+1} = exec_case('X2 ODE-PDE, x0(t-1) in PDE, decay rate 0.1',[diff(x0,t)==-x0; diff(x,t)==diff(x,s,2)+subs(x0,t,t-1); subs(x,s,0)==0; subs(x,s,1)==0],0.1);
x = pde_var(s,[0,1],2);  x0 = pde_var();
R{end+1} = exec_case('X3 ODE-PDE, x(1,t-1) in ODE',[diff(x0,t)==-x0+0.5*subs(subs(x,t,t-1),s,1); diff(x,t)==diff(x,s,2)+x0; subs(x,s,0)==0; subs(diff(x,s),s,1)==0],0);
x = pde_var(s,[0,1],2);
R{end+1} = exec_case('X4 x_t=x_ss-x_ss (A = 0)',[diff(x,t)==diff(x,s,2)-diff(x,s,2); subs(x,s,0)==0; subs(x,s,1)==0],0);
end

results = [R{:}];
fprintf('\n%d of %d cases passed.\n',sum([results.passed]),numel(results));
end



%% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %%
function r = check_case(name,PDE,u_st,group)
% R = CHECK_CASE(NAME,PDE,U_ST,GROUP) converts PDE to a 'pie_struct' PIE
% and an 'npie_struct' PIEn, and compares each operator of PIEn with the
% same operator of PIE on random polynomial arguments.
% INPUT
% - name:   'char', the name of the case;
% - PDE:    'pde_struct', the PDE;
% - u_st:   'pde_struct', a state of PDE, expressed in terms of the PIE
%           state by pdevar2polyopvar;
% - group:  'B': a BVP; 'D': with dynamics; 'Z': with A = 0, a PIE
%           without dynamics. For 'D' and 'Z', PIEn is also compared with
%           convert(PDE,'nonlinear');
% OUTPUT
% - r:      'struct' with fields name, passed and message.
tol = 1e-10;
fails = {};     n_chk = 0;
t0 = tic;
% Assigned by evalc, which takes up what convert prints for delays and
% the warnings of pdevar2polyopvar on rescaled variables.
PIE = [];  PIEn = [];  PIEc = [];  xu = [];  xu2 = [];  xc = [];
try
    evalc('PIE = convert(PDE,''silent'');');
    evalc('PIEn = pie2npie_struct(PIE);');
    if ~strcmp(group,'B')
        evalc('PIEc = convert(PDE,{''silent'',''nonlinear''});');
    end
    chk(isa(PIEn,'npie_struct') && PIEn.is_initialized,'npie_struct, initialized');
    vnames = PIE.space.vars;
    X = rand_args(PIE.space.x,vnames);    W = rand_args(PIE.space.w,vnames);    U = rand_args(PIE.space.u,vnames);
    % The rows of T, Tw, Tu are x, or without dynamics the PDE state
    % x_pde = T*x+Tw*w+Tu*u, with a component per space of the grid of PIE.T.
    is_BVP = ~strcmp(group,'D');
    sp_p = PIE.space.x;
    if is_BVP,  sp_p = grid_space(PIE.T,'out',vnames);  end
    Tx = act_opvar(PIE.T,X,PIE.space.x,vnames,sp_p,vnames);
    chk(maxdiff(Tx,apply_op(PIEn.T,X))<tol && maxdiff(Tx,0*Tx)>0,'T');
    if ~isempty(W),  chk(maxdiff(act_opvar(PIE.Tw,W,PIE.space.w,vnames,sp_p,vnames),apply_op(PIEn.Tw,W))<tol,'Tw');  end
    if ~isempty(U),  chk(maxdiff(act_opvar(PIE.Tu,U,PIE.space.u,vnames,sp_p,vnames),apply_op(PIEn.Tu,U))<tol,'Tu');  end
    % f = A*x; zero without dynamics
    [~,loc] = ismember(PIEn.f.varname,PIEn.space.x.varname);
    fx = apply_poly(PIEn.f,X(loc));
    if is_BVP
        chk(maxdiff(fx,0*fx)==0,'f = 0');
    end
    if ~strcmp(group,'B')
        Ax = act_opvar(PIE.A,X,PIE.space.x,vnames,PIE.space.x,vnames);
        chk(maxdiff(Ax,fx)<tol && (maxdiff(Ax,0*Ax)==0)==is_BVP,'f = A*x');
    end
    % K, Kw, Ku, with rows a space of the grid of PIE.K each
    if size(PIE.K,1)>0
        sp_k = grid_space(PIE.K,'out',vnames);
        Kx = act_opvar(PIE.K,X,PIE.space.x,vnames,sp_k,vnames);   Kx_n = apply_op(PIEn.K,X);
        if ~isempty(W),  Kx = Kx + act_opvar(PIE.Kw,W,PIE.space.w,vnames,sp_k,vnames);  Kx_n = Kx_n + apply_op(PIEn.Kw,W);  end
        if ~isempty(U),  Kx = Kx + act_opvar(PIE.Ku,U,PIE.space.u,vnames,sp_k,vnames);  Kx_n = Kx_n + apply_op(PIEn.Ku,U);  end
        chk(maxdiff(Kx,Kx_n)<tol,'K, Kw, Ku');
    else
        chk(size(PIEn.K,1)==0,'K without rows');
    end
    % pie2pde: the columns of X are the rows of T; the rows of each map are
    % a space of its grid each, in the variables of the map.
    col_types = struct('X','x','T','x','Tw','w','Tu','u','W','w','U','u','Y','y','Z','z');
    for fname = fieldnames(col_types)'
        P = PIE.pie2pde.(fname{1});
        if ~isa(P,'opvar') || ~all(size(P)>0),  continue;  end
        sp_in = PIE.space.(col_types.(fname{1}));
        if strcmp(fname{1},'X'),  sp_in = sp_p;  end
        V = rand_args(sp_in,vnames);
        chk(maxdiff(act_opvar(P,V,sp_in,vnames,grid_space(P,'out',P.vars),P.vars),apply_op(PIEn.pie2pde.(fname{1}),V))<tol,['pie2pde.',fname{1}]);
    end
    chk(isequal(PIEn.pie2pde.X.dims.out(:),PIE.space_pde.x.dims(:)) && isequal(PIEn.pie2pde.T.dims.out(:),PIE.space_pde.x.dims(:)),'rows of pie2pde.X, pie2pde.T = PDE states');
    Tx_n = apply_op(PIEn.T,X);     r0 = cumsum([0;PIEn.T.dims.out(:)]);
    Tx_c = arrayfun(@(i) Tx_n(r0(i)+1:r0(i+1)),1:numel(r0)-1,'UniformOutput',false);
    chk(maxdiff(apply_op(PIEn.pie2pde.X,Tx_c),apply_op(PIEn.pie2pde.T,X))<tol,'pie2pde.X*(T*x) = pie2pde.T*x');
    % pde2pie: from (derivatives of) the PDE states and inputs to the PIE
    for ty = {'x','w','u'}
        p2p = PIE.pde2pie.(ty{1});
        if ~isfield(p2p,'C') || ~isa(p2p.C,'opvar') || ~all(size(p2p.C)>0),  continue;  end
        sp_in = grid_space(p2p.C,'in',p2p.C.vars);    V = rand_args(sp_in,p2p.C.vars);
        chk(maxdiff(act_opvar(p2p.C,V,sp_in,p2p.C.vars,PIE.space.(ty{1}),vnames),apply_op(PIEn.pde2pie.(ty{1}).C,V))<tol,['pde2pie.',ty{1},'.C']);
    end
    % The state u_st in terms of the PIE state: from the npie_struct, the
    % rows of T for a BVP, and the same from the pie_struct (through
    % npie_struct(PIE)) and from convert(PDE,'nonlinear').
    try
        evalc('xu = pdevar2polyopvar(u_st,PIEn,''pie'');');     [~,loc] = ismember(xu.varname,PIEn.space.x.varname);
        xu_val = apply_poly(xu,X(loc));
        evalc('xu2 = pdevar2polyopvar(u_st,PIE,''pie'');');     [~,loc] = ismember(xu2.varname,PIEn.space.x.varname);
        chk(maxdiff(apply_poly(xu2,X(loc)),xu_val)<tol,'pdevar2polyopvar from the pie_struct');
        if strcmp(group,'B')
            sp_pde = PIE.space_pde.x;   k = find(sp_pde.ID==u_st.x{1}.ID);   r0 = cumsum([0;sp_pde.dims(:)]);
            Tx_pde = act_opvar(PIE.T,X,PIE.space.x,vnames,sp_pde,vnames);
            chk(maxdiff(Tx_pde(r0(k)+1:r0(k+1)),xu_val)<tol,'pdevar2polyopvar = rows of T');
        else
            evalc('xc = pdevar2polyopvar(u_st,PIEc,''pie'');');  [~,loc] = ismember(xc.varname,PIEc.space.x.varname);
            chk(maxdiff(apply_poly(xc,X(loc)),xu_val)<tol,'pdevar2polyopvar = that from convert(PDE,''nonlinear'')');
        end
    catch ME
        % A state defined by the inputs as well cannot be expressed by x alone.
        chk(contains(ME.message,'depends on the inputs'),['pdevar2polyopvar: ',ME.message]);
    end
    % convert(PDE,'nonlinear'), built independently: the same components
    % and operators.
    if ~isempty(PIEc)
        is_same = isequal(PIEc.space.vars,PIEn.space.vars) && isequal(PIEc.space.x.dims(:),PIEn.space.x.dims(:))...
                    && isequal(logical(PIEc.space.x.depmat),logical(PIEn.space.x.depmat));
        chk(is_same,'components = those of convert(PDE,''nonlinear'')');
        if is_same
            chk(isequal(PIEc.T.dims.out(:),PIEn.T.dims.out(:)) && maxdiff(apply_op(PIEc.T,X),Tx_n)<tol,'T = that of convert(PDE,''nonlinear'')');
            [~,loc] = ismember(PIEc.f.varname,PIEc.space.x.varname);
            chk(maxdiff(apply_poly(PIEc.f,X(loc)),fx)<tol,'f = that of convert(PDE,''nonlinear'')');
            chk(maxdiff(apply_op(PIEc.pie2pde.X,Tx_c),apply_op(PIEn.pie2pde.X,Tx_c))<tol,'pie2pde.X = that of convert(PDE,''nonlinear'')');
            for fname = {'T','Tw','Tu','W','U','Y','Z'}
                Pc = PIEc.pie2pde.(fname{1});   Pn = PIEn.pie2pde.(fname{1});
                if isempty(Pc.ops) && isempty(Pn.ops),  continue;  end
                V = rand_args(PIE.space.(col_types.(fname{1})),vnames);
                chk(~isempty(Pc.ops) && ~isempty(Pn.ops) && maxdiff(apply_op(Pc,V),apply_op(Pn,V))<tol,['pie2pde.',fname{1},' = that of convert(PDE,''nonlinear'')']);
            end
        end
    end
    evalc('display(PIEn,''PIEn'')');
catch ME
    fails{end+1} = ['aborted: ',ME.message];
end
if isempty(fails)
    msg = sprintf('%d checks, %.1f s',n_chk,toc(t0));
else
    msg = strjoin(fails,'; ');
end
r = report(name,isempty(fails),msg);

    function chk(is_ok,label)
        % Count the check, and record its label if it fails.
        n_chk = n_chk+1;
        if ~is_ok,  fails{end+1} = label;  end
    end
end



%% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %%
function r = exec_case(name,PDE,lambda)
% R = EXEC_CASE(NAME,PDE,LAMBDA) runs the stability test on the
% 'pie_struct' of PDE (converted to an 'npie_struct' by the executive) and
% on convert(PDE,'nonlinear'), and requires both to be feasible with the
% same constant C.
% INPUT
% - name:   'char', the name of the case;
% - PDE:    'pde_struct', a PDE whose stability can be verified;
% - lambda: nonnegative scalar, the decay rate;
% OUTPUT
% - r:      'struct' with fields name, passed and message.
t0 = tic;
try
    PIE = [];  PIEc = [];  info = [];  info_c = [];        % assigned by evalc
    evalc('PIE = convert(PDE,''silent''); PIEc = convert(PDE,{''silent'',''nonlinear''});');
    evalc('[~,info] = PIESOS_stability_global(PIE,lambda);');
    evalc('[~,info_c] = PIESOS_stability_global(PIEc,lambda);');
    is_ok = info.feasible && info_c.feasible && abs(info.C-info_c.C)<=1e-4*max(1,abs(info_c.C));
    msg = sprintf('feasible %d / %d, C = %.6g / %.6g, %.1f s',info.feasible,info_c.feasible,info.C,info_c.C,toc(t0));
catch ME
    is_ok = false;      msg = ['aborted: ',ME.message];
end
r = report(name,is_ok,msg);
end



%% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %%
function X = rand_args(sp,vnames)
% X = RAND_ARGS(SP,VNAMES) returns a random polynomial, quadratic in each
% variable and with products of consecutive variables, for each component
% of the space SP.
% INPUT
% - sp:     'struct' with fields dims (sizes of the components) and depmat
%           (variables of each component, as columns of VNAMES);
% - vnames: 'cellstr', the names of the variables;
% OUTPUT
% - X:      1 x ncomps cell of 'polynomial' column vectors.
X = cell(1,numel(sp.dims));
for c=1:numel(X)
    vars = vnames(logical(sp.depmat(c,:)));     d = sp.dims(c);
    p = polynomial(rand(d,1)-0.5);
    for i=1:numel(vars)
        v = polynomial(vars(i));
        p = p + (rand(d,1)-0.5)*v + (rand(d,1)-0.5)*v^2;
        if i>1,  p = p + (rand(d,1)-0.5)*v*polynomial(vars(i-1));  end
    end
    X{c} = p;
end
end



%% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %%
function sp = grid_space(P,side,vnames)
% SP = GRID_SPACE(P,SIDE,VNAMES) returns the spaces of the grid of P with
% nonzero size on the side 'in' or 'out', as components.
% INPUT
% - P:      'opvar' object;
% - side:   'in' or 'out';
% - vnames: 'cellstr', the names of the variables, including P.vars;
% OUTPUT
% - sp:     'struct' with fields dims and depmat (columns VNAMES).
dims = P.(['dim_',side])(:);    dep = logical(P.(['space_',side]));
keep = dims>0;                  [~,loc] = ismember(P.vars,vnames);
depmat = false(nnz(keep),numel(vnames));    depmat(:,loc) = dep(keep,:);
sp = struct('dims',dims(keep),'depmat',depmat);
end



%% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %%
function Y = act_opvar(P,X,sp_in,vn_in,sp_out,vn_out)
% Y = ACT_OPVAR(P,X,SP_IN,VN_IN,SP_OUT,VN_OUT) applies the 'opvar' P, block
% by block (apply_sopvar), to the components X of the space SP_IN, and
% returns the rows of the components of SP_OUT, stacked. Each component is
% matched with a space of the grid of P with the same variables, in order,
% so that two components in L2[s] are consecutive rows of a space L2^2[s].
% INPUT
% - P:              'opvar' object;
% - X:              cell of 'polynomial' column vectors, a component of
%                   SP_IN each;
% - sp_in, sp_out:  'struct' with fields dims and depmat;
% - vn_in, vn_out:  'cellstr', the variables of the columns of the depmat
%                   of SP_IN and SP_OUT;
% OUTPUT
% - Y:              'polynomial' column vector.
sps = {sp_in,sp_out};   vns = {vn_in,vn_out};   sides = {'in','out'};
grid_idx = cell(1,2);   row_idcs = cell(1,2);
for k=1:2
    sp = sps{k};    gdims = P.(['dim_',sides{k}])(:);   mask = logical(P.(['space_',sides{k}]));
    gnames = arrayfun(@(r) strjoin(sort(P.vars(mask(r,:))),','),1:numel(gdims),'UniformOutput',false);
    used = zeros(numel(gdims),1);
    grid_idx{k} = zeros(numel(sp.dims),1);      row_idcs{k} = cell(numel(sp.dims),1);
    for c=1:numel(sp.dims)
        cname = strjoin(sort(vns{k}(logical(sp.depmat(c,:)))),',');
        j = find(strcmp(gnames,cname) & (gdims-used)'>=sp.dims(c),1);
        if isempty(j),  error('Component %d of the %sput space matches no space of the operator.',c,sides{k});  end
        grid_idx{k}(c) = j;     row_idcs{k}{c} = used(j)+(1:sp.dims(c));    used(j) = used(j)+sp.dims(c);
    end
end
Y = cell(numel(grid_idx{2}),1);
for r=1:numel(grid_idx{2})
    Y{r} = polynomial(zeros(sp_out.dims(r),1));
    for c=1:numel(grid_idx{1})
        B = P.C{grid_idx{2}(r),grid_idx{1}(c)};
        if ~isempty(B),  Y{r} = Y{r} + apply_sopvar(B(row_idcs{2}{r},row_idcs{1}{c}),X{c});  end
    end
end
Y = vertcat(Y{:});
end



%% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %%
function e = maxdiff(A,B)
% E = MAXDIFF(A,B) returns the largest absolute coefficient of A - B.
% INPUT
% - A, B:  'polynomial' or 'double' arrays of the same size;
% OUTPUT
% - e:     'double' scalar.
D = polynomial(A) - polynomial(B);
e = full(max(abs(D.coefficient(:))));
if isempty(e),  e = 0;  end
end



%% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %%
function r = report(name,passed,msg)
% R = REPORT(NAME,PASSED,MSG) prints and returns the result of a case.
% INPUT
% - name:    'char', the name of the case;
% - passed:  logical scalar;
% - msg:     'char', details;
% OUTPUT
% - r:       'struct' with fields name, passed and message.
if passed,  tag = 'PASS';  else,  tag = 'FAIL';  end
fprintf('%s  %-46s %s\n',tag,name,msg);
r = struct('name',name,'passed',logical(passed),'message',msg);
end
