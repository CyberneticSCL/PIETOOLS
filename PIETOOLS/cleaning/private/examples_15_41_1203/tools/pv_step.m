function pv_step(cs)
% PV_STEP(CS): the a posteriori check POST_VERIFY (the storage of the solve
% fixed, the slack sought alone) on the stability test the library path
% left in the base workspace, unshifted and with the PIE shifted by 10
% (a sound check fails there). MMP, 12/03/2026.
PIE = evalin('base','PIE');     S = evalin('base','settings');
form = evalin('base','stability_form');
prog = evalin('base','prog_stability');     info = evalin('base','info_stability');
for delta = [0 10]
    [ok,r2,pre] = post_verify(PIE,S,form,prog,info,delta);
    fprintf('##### case %s  post_verify delta %g: ok %d, status %s, eta %.2e, fr %.3f, %d variables; %s\n', ...
        cs,delta,ok,r2.status,r2.eta,r2.fr,r2.ndec,pre);
end
end
