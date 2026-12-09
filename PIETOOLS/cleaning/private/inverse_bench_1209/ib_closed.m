function [maxre,gain] = ib_closed(PIE,G,kind)
% [MAXRE,GAIN] = IB_CLOSED(PIE,G,KIND) for a 1-D PIE: the closed loop with
% the state feedback u = G x (KIND 'ctrl', closedLoopPIE), or the error
% dynamics of the Luenberger estimator with gain G (KIND 'est'),
%   T e_t = (A + G C2) e + (B1 + G D21) w,   z_e = C1 e + D11 w,
% and PIE_WITNESS of it at Legendre degree 24: the largest real part of the
% finite spectrum and the numerical H-infinity gain. NaN where it fails.
%
% DB, 12/09/2026: Initial coding.
maxre = NaN;    gain = NaN;
try
    if strcmp(kind,'ctrl')
        PCL = closedLoopPIE(PIE,G);
    else
        D11 = PIE.D11;  if isempty(D11),    D11 = 0;    end
        PCL = piess(PIE.T,PIE.A+G*PIE.C2,PIE.B1+G*PIE.D21,PIE.C1,D11);
    end
    o = struct('N_cheb',24);
    W = pie_witness(PCL,'rate',o);  if W.ok,  maxre = W.maxre;  end
    W = pie_witness(PCL,'gain',o);  if W.ok,  gain = W.gain;    end
catch ME
    fprintf('IB_CLOSED: %s\n',ME.message);
end
end
