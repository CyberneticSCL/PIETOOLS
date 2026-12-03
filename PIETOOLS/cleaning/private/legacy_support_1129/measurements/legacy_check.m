function legacy_check(H)
% LEGACY_CHECK(H) runs the probes of cleaning/private/legacy_support_1129/
% LEGACY_SUPPORT.md on the export H of commit 081bd209: each probe makes a
% PIETOOLS 2025 (or 2022) call and prints
%   id | PASS/FAIL | expected outcome | outcome | message
% where an outcome is 'ok' (no error) or the error identifier, and PASS
% means the outcome contains the expected text. The probes record what the
% code does with a 2025 call; a FAIL is a disagreement with the survey,
% not a defect of the code.
% MMP, 11/29/2026.
legacy_setup(H,{'opvar','dopvar','lpiprogram','poslpivar','poslpivar_legacy', ...
    'lpivar','lpi_ineq','lpi_eq','lpisettings','lpisettings_stock','settings_2d_stock', ...
    'settings_PIETOOLS_light','exec_sop_settings','PIETOOLS_stability','PIETOOLS_Hinf_gain', ...
    'PIETOOLS_PDEstability','getController','closedLoopPIE','lpiscript','mat2opvar', ...
    'pie_struct','pde_var','pvar','examples_pde_library_PIESIM_1D','convert_PIETOOLS_PDE', ...
    'PIESIM','sys','convert_PIETOOLS_DDE','convert_PIETOOLS_DDE2PIE_legacy','initialize_PIETOOLS_DDE'});
fprintf('## LEGACY_CHECK %s, MATLAB %s\n',char(datetime('now')),version);
pvar s s_dum s1 s1_dum t

%% Operator classes (2025 'opvar' fields on the container)
probe('O1','ok',@o_fields);
probe('O2','opvar:setDim',@() o_setdim());
probe('O3','badKernelVar',@() o_kernel_s1(true));
probe('O4','ok',@() o_kernel_s1(false));
probe('O5','ok',@() assert(exist('opvar2d')==0 && exist('dopvar2d')==0)); %#ok<EXIST>
P2 = o_two();
probe('O6','nonScalarNumeric',@() [1 2;3 4]*P2);
probe('O7','horzcatBadOperand',@() [P2, zeros(2,1)]);
probe('O8','plus:badInput',@() P2 + eye(2));
probe('O9','mat2opvar:call2025',@() mat2opvar(eye(2),[1 1;1 1],[s1,s1_dum],[0 1]));
probe('O10','error',@() inv(P2,1e-8));
probe('O11','ok',@() assert(isa(P2(1,1),'opvar') && isequal(size(P2),[2 2])));
probe('O12','parenAssign',@() o_parenassign(P2));

%% LPI programming
probe('L1','ok',@() lpiprogram(s,[0 1]));
probe('L2','ok',@() lpiprogram(s,s_dum,[0 1]));
prog = lpiprogram(s,[0 1]);
probe('L3','poslpivar:call2025',@() poslpivar(prog,[0;1],{1,[1 1 1],[1 1 1]}));
probe('L4','lpivar:call2025',@() lpivar(prog,[0 0;1 1],[1 1 1]));
X = o_one();
probe('L5','ok',@() l_legacy(prog,X));
[progP,P] = poslpivar_legacy(prog,X,{1,[1 1 1],[1 1 1]},struct('psatz',1));
probe('L6','lpi_ineq:call2025',@() lpi_ineq(progP,P,struct('sep',1)));
probe('L7','ok',@() lpi_ineq(progP,P,struct('psatz',1)));
probe('L8','ok',@() lpi_eq(progP,P,'symmetric'));
probe('L9','error',@() lpi_eq(progP,P,'foo'));

%% Settings
probe('S1','ok',@s_script);
probe('S2','ok',@() assert(isfield(lpisettings('heavy'),'lpi')));
probe('S3','exec_sop_settings:retired',@() s_old('options1'));
probe('S4','exec_sop_settings:retired',@() s_old('dd1'));
probe('S5','ok',@() assert(strcmp(getfield(lpisettings_stock('light'),'sop','slack'),'stock'))); %#ok<GFLD>
probe('S6','ok',@() assert(isstruct(settings_2d_stock('heavy'))));

%% Executives
ret = dir(fullfile(H,'executives','retired_2025','*.m'));
nret = 0;
for k = 1:numel(ret)
    nm = ret(k).name(1:end-2);
    try,  feval(nm);  catch ME,  nret = nret + endsWith(ME.identifier,':retired');  end
end
fprintf('E1     | %s | %d of %d retired names stop with <name>:retired\n',tf(nret==numel(ret)),nret,numel(ret));
probe('E2','ok',@() assert(exist('PIETOOLS_stability_dual')==0 && exist('getObserver_2D')==0 && exist('get_eq_opts_2D')==0)); %#ok<EXIST>
probe('E3','getController:call2025',@() getController(X,X,1e-3));
% A 1-D heat equation with a distributed disturbance, as in the 2025 demos
xs = pde_var('state',1,s,[0 1]);   w = pde_var('input',1);   z = pde_var('output',1);
PDE = [diff(xs,t)==diff(xs,s,2)+w;  z==int(xs,s,[0 1]);  subs(xs,s,0)==0;  subs(xs,s,1)==0];
tmp = evalc('PIE = convert(PDE,''pie'');'); %#ok<NASGU>
probe('E4','ok',@() assert(isa(PIE.B1,'opvar') && isa(PIE.C1,'opvar') && isa(PIE.D11,'opvar')));
settings = lpisettings('light');   settings.sos_opts.solver = 'mosek';
probe('E5','ok',@() e_stab(PIE,settings));
probe('E6','ok',@() e_hinf(PIE,settings));
probe('E7','ok',@() e_script(PIE));

%% Parser, converters, PIESIM
syms sx st
% Example 1 of the PIESIM library: heat equation on [0.2,0.9], Dirichlet
% inputs, exact solution sin(pi*x)*exp(-0.5*pi^2*t); batch struct
[PDE_b,uin] = examples_pde_library_PIESIM_1D(1);
probe('P1','ok',@() c_convert(PDE_b));
PDE_t = terms_ex1();            % the same PDE in the legacy terms struct
probe('P2','ok',@() c_convert(PDE_t));
probe('P3','ok',@() assert(exist('state')==0 && exist('terms')==0 && isa(sys(),'sys'))); %#ok<EXIST>
probe('P4','ok',@() p_compat(PIE));
opts = struct('plot','no','N',8,'tf',0.1,'intScheme',1,'Norder',2,'dt',1e-3);
probe('P5','ok',@() p_sim(PDE_b,opts,uin,'P5 batch'));
probe('P6','ok',@() p_sim(PDE_t,opts,uin,'P6 terms'));
probe('P7','sym',@() p_ic(PDE,opts,sx,st,true));
probe('P7b','ok',@() p_ic(PDE,opts,sx,st,false));
probe('P8','ok',@() p_dde(struct('A0',-2,'Ai',{{1}},'tau',1)));
probe('P9','error',@() convert_PIETOOLS_PDE(PDE,struct('x',1),'pie'));
fprintf('## LEGACY_CHECK DONE %s\n',char(datetime('now')));
end

%% Parser, converter and PIESIM probes
function c_convert(PDEs)
PIEx = convert_PIETOOLS_PDE(PDEs);
assert(isa(PIEx,'pie_struct') && isa(PIEx.T,'opvar'));
end
function PDE = terms_ex1()
% The legacy terms struct of example 1 (the block commented out in
% examples_pde_library_PIESIM_1D, case 1)
PDE.dom = [0.2 0.9];
PDE.n.n_pde = [0,0,1];  PDE.n.nw = 2;  PDE.n.nv = 2;
PDE.PDE.A{1} = struct('Lstate',2,'Rstate',2,'D',2,'I',0,'coeff',0.5);
PDE.BC.Ebb{1} = struct('coeff',[1;0],'Rstate',2,'delta',0);
PDE.BC.Ebb{2} = struct('coeff',[0;1],'Rstate',2,'delta',1);
PDE.BC.Ebv = [1 0;0 1];
PDE.ODE.Dvw = [1 0;0 1];
end
function p_compat(PIE)
v = PIE.vars;   xt = PIE.x_tab;
assert(isa(v,'polynomial') && isequal(size(v),[1 2]) && size(xt,2)==4 && isequal(PIE.T1,PIE.Tw));
end
function p_sim(PDEs,opts,uin,label)
[solution,grid] = PIESIM(PDEs,opts,uin);
x = grid(:);    u = solution.final.primary{2}(:,1);
ex = sin(pi*x)*exp(-0.5*pi^2*opts.tf);
fprintf('         %s: max |u - exact| at tf = %g: %.2e (max |exact| %.3f)\n',label,opts.tf,max(abs(u-ex)),max(abs(ex)));
end
function p_ic(PDE,opts,sx,st,old)
% x_t = x_ss + w on [0,1], w = 0, x(0) = sin(pi*s): x(tf) has maximum
% exp(-pi^2*tf). OLD: the 2025 call PIESIM(PDE,opts,uinput,n_pde) with
% uinput.ic.PDE (V examples_pde_library_PIESIM_1D.m:107); otherwise the
% single list uinput.ic of this release.
uin.w = 0*st;
if old,   uin.ic.PDE = sin(pi*sx);    [sol,~] = PIESIM(PDE,opts,uin,1);
else,     uin.ic = sin(pi*sx);        [sol,~] = PIESIM(PDE,opts,uin);
end
fprintf('         P7b max |x(tf)| %.4g (exact %.4g)\n',max(abs(sol.final.primary{2}(:))),exp(-pi^2*opts.tf));
end
function p_dde(DDE)
PIEd = convert_PIETOOLS_DDE(DDE,'pie');
assert(isa(PIEd,'pie_struct'));
lastwarn('');
PIEl = convert_PIETOOLS_DDE2PIE_legacy(initialize_PIETOOLS_DDE(DDE));
wm = lastwarn;
assert(isa(PIEl,'pie_struct'));
fprintf('         P8 legacy route warning: "%s"; exist(minimize_PIETOOLS_DDE2PIE) = %d\n', ...
    strtok(wm,newline),exist('minimize_PIETOOLS_DDE2PIE')); %#ok<EXIST>
end

%% Probe driver
function probe(id,expect,f)
msg = '';
try
    f();  got = 'ok';
catch ME
    got = ME.identifier;  if isempty(got),  got = 'error(no id)';  end
    msg = strtok(ME.message,newline);
end
pass = contains(got,expect) || (strcmp(expect,'error') && ~strcmp(got,'ok'));
fprintf('%-6s | %s | expect %-26s | got %-36s | %s\n',id,tf(pass),expect,got,msg(1:min(end,90)));
end
function s = tf(b),  if b,  s = 'PASS';  else,  s = 'FAIL';  end,  end

%% Operator probes
function o_fields()
% 2025 field writes and reads, and the warning each first use gives
pvar s
lastwarn('');
opvar P;
P.R.R0 = 1+s;   [~,w1] = lastwarn;  lastwarn('');
v = P.R.R0;     [~,w2] = lastwarn;
assert(isa(v,'polynomial') && isequal(double(subs(v,s,0.5)),1.5));
fprintf('         O1 warnings: write ''%s'', read ''%s''; P.I = %s, var1 = %s\n', ...
    w1,w2,mat2str(P.I),char(P.var1.varname{1}));
end
function o_setdim()
opvar P;   P.dim = [0 0;1 1];
end
function o_kernel_s1(setI)
pvar s1
opvar P;
if setI,  P.I = [0 1];  end
P.R.R1 = s1;
end
function P = o_two()
opvar P;   P.R.R0 = eye(2);
end
function P = o_one()
opvar P;   P.R.R0 = 1;
end
function o_parenassign(P)
P(1,:) = []; %#ok<NASGU>
end

%% LPI probes
function l_legacy(prog,X)
[~,P] = poslpivar_legacy(prog,X,{1,[1 1 1],[1 1 1]},struct('psatz',1));
assert(isa(P,'dopvar'));
end

%% Settings probes
function s_script()
% settings_PIETOOLS_light is a function in both releases (V: 'function
% settings = settings_PIETOOLS_light()'), called as below in 2025
settings = settings_PIETOOLS_light;
assert(isfield(settings,'lpi') && ~isfield(settings,'dd1'));
end
function s_old(f)
st = lpisettings('light');
switch f
    case 'options1',  st.options1.sep = 1;
    case 'dd1',       st.dd1 = {1,[1 1 1],[1 1 1]};
end
exec_sop_settings(st);
end

%% Executive probes
function e_stab(PIE,settings)
[prog,P] = PIETOOLS_stability(PIE,settings);
R0 = P.R.R0;
fprintf('         E5 stability (2022 call): pinf %g dinf %g, P.R.R0 is %s\n', ...
    prog.solinfo.info.pinf,prog.solinfo.info.dinf,class(R0));
assert(prog.solinfo.info.pinf==0 && prog.solinfo.info.dinf==0);
end
function e_hinf(PIE,settings)
[~,~,gam] = PIETOOLS_Hinf_gain(PIE,settings);
fprintf('         E6 Hinf_gain (2025 call): gam = %.6g\n',gam);
assert(isfinite(gam));
end
function e_script(PIE)
prog = lpiscript(PIE,'stability','light');
fprintf('         E7 lpiscript(PIE,''stability'',''light''): pinf %g dinf %g\n', ...
    prog.solinfo.info.pinf,prog.solinfo.info.dinf);
end
