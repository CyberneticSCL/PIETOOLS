function ds_probe(H)
% DS_PROBE(H) first probe on the export H: cost and the size of the
% effects. Stability (1-D default settings, 'heavy') of the Dirichlet heat
% equation on [0,2] at lam = 2 (S8 of positivity_1202) and on [10,11] at
% lam = 0.9 lam*; the gain (default 'light', form 'Q') on [10,11] at lam =
% 0; each in versions a, b, c (DS_ROW). Rows to results/probe.csv.
% MMP, 12/03/2026.
ds_setup(H);
out = fullfile(fileparts(mfilename('fullpath')),'..','results','probe.csv');
cases = {'stab','D',[0 2],2; 'stab','D',[10 11],0.9*pi^2; 'hinf','G',[10 11],0};
for i = 1:size(cases,1)
    for v = {'a','b','c'}
        tag = sprintf('P%d%s',i,v{1});
        r = ds_row(cases{i,1},cases{i,2},cases{i,3},cases{i,4},v{1},[],tag);
        ds_write(out,r);
    end
end
fprintf('## ds_probe done %s, peak %.2f GB\n',char(datetime('now')),ds_peak());
end
