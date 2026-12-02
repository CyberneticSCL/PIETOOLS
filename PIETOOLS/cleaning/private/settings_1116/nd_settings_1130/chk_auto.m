% CHK_AUTO: PIETOOLS_auto_execute with Hinf_estimator_form = 'Q', without
% a form, and with Hinf_control_form = 'Q' on the 1-D damped wave
% (12/01/2026); a script in the base workspace (the dispatcher evaluates
% the executives there).
root = 'C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS';
if isempty(which('poslpivar')),  run(fullfile(root,'pietools_path_update.m'));  end
warning('off','sopvar:noncanonicalMultiplier');   warning('off','sdopvar:noncanonicalMultiplier');
pvar s1
clear stateNameGenerator
x1 = pde_var(1,s1,[0,1]);   x2 = pde_var(1,s1,[0,1]);   w = pde_var('in',1,s1,[0,1]);
z = pde_var('out',1);   y = pde_var('sense',1);
PDE = [diff(x1,'t')==x2;   diff(x2,'t')==diff(x1,s1,2)-2*x2+w;   z==int(x1,s1,[0,1]);   y==int(x2,s1,[0,1]);
       subs(x1,s1,0)==0;   subs(x1,s1,1)==0];
PIE = convert_PIETOOLS_PDE(PDE);
settings = lpisettings('light');    settings.sop.verbose = false;
Hinf_estimator = 1;     Hinf_estimator_form = 'Q';
PIETOOLS_auto_execute
fprintf('AUTO est Q: storage_form %s, %s, gamma %.8g, L class %s\n',info_estimator.storage_form,info_estimator.status,Hinf_gain_estimator,class(L_estimator));
clear Hinf_estimator_form
PIETOOLS_auto_execute
fprintf('AUTO est (no form): storage_form %s, %s, gamma %.8g\n',info_estimator.storage_form,info_estimator.status,Hinf_gain_estimator);
clear Hinf_estimator PIE PDE stateNameGenerator
x1 = pde_var(1,s1,[0,1]);   x2 = pde_var(1,s1,[0,1]);   w = pde_var('in',1,s1,[0,1]);
z = pde_var('out',2);   u = pde_var('control',1);
PDE = [diff(x1,'t')==x2;   diff(x2,'t')==diff(x1,s1,2)-2*x2+w+(s1*(1-s1))*u;   z==[int(x1,s1,[0,1]); u];
       subs(x1,s1,0)==0;   subs(x1,s1,1)==0];
PIE = convert_PIETOOLS_PDE(PDE);
Hinf_control = 1;       Hinf_control_form = 'Q';
PIETOOLS_auto_execute
fprintf('AUTO ctl Q: storage_form %s, %s, gamma %.8g, K class %s\n',info_control.storage_form,info_control.status,Hinf_gain_control,class(K_control));
