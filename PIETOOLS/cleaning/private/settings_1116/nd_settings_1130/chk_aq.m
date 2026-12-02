function chk_aq()
% CHK_AQ: soundness probe of the 'Q' estimator (12/01/2026): on 1-D plants
% where 'P' applies, the 'Q' and 'P' bounds, the residual of Q'*L = Z (P*L
% = Z) of the extracted L, and the closed loop A + L*C2 by
% PIETOOLS_Hinf_gain 'Q' with its 1-D witness (a lower bound of the true
% gain). Rows AQ.
root = 'C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS';
if isempty(which('poslpivar')),  run(fullfile(root,'pietools_path_update.m'));  end
warning('off','sopvar:noncanonicalMultiplier');   warning('off','sdopvar:noncanonicalMultiplier');
pvar s t
cs = {};
clear stateNameGenerator
x = pde_var(1,s,[0,1]);     w = pde_var('in',1);    y = pde_var('sense',1);     z = pde_var('out',1);
PDE = [diff(x,t,1)==diff(x,s,2)+0.5*pi^2*x+(s*(1-s))*w;   z==int(x,s,[0,1]);   y==subs(x,s,0.5)*0+int(s*x,s,[0,1]);
       subs(x,s,0)==0;  subs(x,s,1)==0];
cs(end+1,:) = {'heat z=int x, y=int s x',convert_PIETOOLS_PDE(PDE)};
clear stateNameGenerator
x = pde_var(1,s,[0,1]);     w = pde_var('in',1);    y = pde_var('sense',1);     z = pde_var('out',1);
PDE = [diff(x,t,1)==diff(x,s,2)+0.5*pi^2*x+(s*(1-s))*w;   z==int(x,s,[0,1]);   y==subs(diff(x,s),s,1);
       subs(x,s,0)==0;  subs(x,s,1)==0];
cs(end+1,:) = {'heat z=int x, y=x_s(1)',convert_PIETOOLS_PDE(PDE)};
clear stateNameGenerator
[PDE,~,st0] = PIETOOLS_PDE_Ex_Heat_Eq_with_Observed_Output(0,{});
cs(end+1,:) = {'library heat observer',convert_PIETOOLS_PDE(PDE)};
st = lpisettings('light');  st.sop.verbose = false;
for k = 1:size(cs,1)
    PIE = cs{k,2};
    for fm = {'P','Q'}
        [~,L,g,P,Z,info] = PIETOOLS_Hinf_estimator(PIE,st,fm{1});
        res = NaN;  gc = NaN;   lb = NaN;   stc = '-';
        if isa(L,'opvar')
            R = P*L - Z;    res = sqrt(trR(R'*R)/trR(Z'*Z));
            PIEc = PIE;     PIEc.A = PIE.A + L*PIE.C2;
            try,    if ~(PIE.D21==0),   PIEc.B1 = PIE.B1 + L*PIE.D21;   end;   catch,  end
            [~,~,gc,ic] = PIETOOLS_Hinf_gain(PIEc,st,'Q');  stc = ic.status;
            if isfield(ic,'gain_lb'),   lb = ic.gain_lb;    end
        end
        fprintf('AQ %s %s: %s, gamma %.6g (eta %.1g), residual %.2g; closed loop %s %.6g, witness %.6g\n', ...
            cs{k,1},fm{1},info.status,g,info.hist(end).eta,res,stc,gc,lb);
    end
end
end

function t = trR(X)
% T = TRR(X): the trace of an 'opvar' X from R^n to R^n.
t = 0;
for i = 1:min(size(X.C))
    b = X.C{i,i};
    if ~isempty(b),     t = t + trace(full(b.params{1}));   end
end
end
