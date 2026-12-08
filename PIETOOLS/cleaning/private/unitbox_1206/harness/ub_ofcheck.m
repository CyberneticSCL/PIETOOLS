function ub_ofcheck(H,as)
% UB_OFCHECK(H,AS) the closed-loop check of PIETOOLS_Hinf_OFcontrol on the
% plant of UE_SYN on [a,a+1], a in AS, formed two ways: (1) on the PIE domain
% with the returned controller, as UE_SYN does; (2) on the unit box, from
% info.unitbox.PIE and the returned controller mapped forward again by
% EXEC_UNITBOX. Each closed loop by PIETOOLS_Hinf_gain 'Q'. Separates an
% error of the controller from the conditioning of the composition on the
% PIE domain. MMP, 12/06/2026 (scratch test of the unit-box gate).
ds_setup(H);
for a = as
    PIE = sys(a);
    stOF = lpisettings('light');    stOF.eppos = 1e-7;  stOF.eppos2 = 1e-7;
    [~,Kc,gam,info] = PIETOOLS_Hinf_OFcontrol(PIE,stOF);
    [~,~,g1,i1] = PIETOOLS_Hinf_gain(closedLoopPIE(PIE,Kc,'dynamic'),[],'Q');
    g2 = NaN;   s2 = '-';
    if isfield(info,'unitbox') && ~isempty(info.unitbox)
        ub = info.unitbox;  ubf = ub;   ubf.dom = repmat([0 1],size(ub.dom,1),1);
        Ku = exec_unitbox(ubf,Kc);      % the returned controller, mapped to [0,1] again
        [~,~,g2,i2] = PIETOOLS_Hinf_gain(closedLoopPIE(ub.PIE,Ku,'dynamic'),[],'Q');     s2 = i2.status;
    end
    fprintf('## a = %g: OF gam %.8g (%s); closed loop on the PIE domain %.8g (%s); on the unit box %.8g (%s)\n', ...
            a,gam,info.status,g1,i1.status,g2,s2);
end
fprintf('## ub_ofcheck done %s, peak %.2f GB\n',char(datetime('now')),ds_peak());
end

function PIE = sys(a)
% the PIE of the heat equation on [a, a+1] of UE_SYN
pvar t s
d = [a a+1];    lam = pi^2/2;
u = pde_var('state',1,s,d);
w = pde_var('in',1);    v = pde_var('control',1);
z = pde_var('out',2);   y = pde_var('sense',1);
PDE = [diff(u,t)==diff(u,s,2)+lam*u+w+v;
       z==[int(u,s,d); v];
       y==int((s-a)*u,s,d);
       subs(u,s,d(1))==0; subs(u,s,d(2))==0];
evalc('PIE = convert(PDE,''pie'');');
end
