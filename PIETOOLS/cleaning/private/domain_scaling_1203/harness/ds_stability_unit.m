function [prog,P,info] = ds_stability_unit(PIE,settings,form)
% [PROG,P,INFO] = DS_STABILITY_UNIT(PIE,SETTINGS,FORM) PROTOTYPE of
% PIETOOLS_stability with the LPI posed on the unit box: for a PIE on a box
% other than [0,1]^nv, the stock executive runs on U*PIE*U' (DS_UNITPIE, U
% the unitary change of variables onto the unit box), which has the
% spectrum of the PIE, and the Lyapunov operator returned on the domain of
% the PIE is P = U'*Pu*U (RESCALE_DOM back), Pu the solved operator on the
% unit box: <Tx, P Tx> on L2 of the domain equals <Tu y, Pu Tu y>, y = Ux.
% Certification and the a posteriori checks belong to the unit box, where
% the SDP is solved (the map back inflates coefficients: Finding 7 of
% cleaning/private/positivity_1202/REPORT.md). Inputs and outputs as
% PIETOOLS_stability; INFO gains the field unitbox, a struct with dom (the
% domain of the PIE), err (the rounding bounds of the change of variables
% per operator, RESCALE_DOM) and Pu, or [] when the PIE is on the unit box.
% Prototype for cleaning/private/domain_scaling_1203; not a toolbox file.
% MMP, 12/03/2026.
if nargin<2,    settings = [];  end
if nargin<3 || isempty(form),   form = 'P';     end
nv = size(PIE.dom,1);   unit = repmat([0 1],nv,1);
if isequal(PIE.dom,unit)
    [prog,P,info] = PIETOOLS_stability(PIE,settings,form);
    info.unitbox = [];
    return
end
[PIEu,err] = ds_unitpie(PIE);
[prog,Pu,info] = PIETOOLS_stability(PIEu,settings,form);
P = [];
if ~isempty(Pu)
    [~,iv] = ismember(Pu.vars,PIEu.space.vars);     % rows of the domain, in the order of Pu.vars
    P = ds_pos('rescale_dom',Pu,PIE.dom(iv,:));
end
info.unitbox = struct('dom',PIE.dom,'err',err,'Pu',Pu);
end
