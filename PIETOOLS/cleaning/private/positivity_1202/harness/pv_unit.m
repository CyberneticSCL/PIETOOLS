function pv_unit(H,parts)
% PV_UNIT(H,PARTS) runs testing_codes/private/executives/tests/
% test_positivity(PARTS) on the export H alone.
% MMP, 12/02/2026.
pv_setup(H);
here = pwd;     addpath(here);      % pv_peak, after the cd below
cd(fullfile(H,'testing_codes','private','executives','tests'));
c = onCleanup(@() cd(here));
test_positivity(parts);
fprintf('## pv_unit done %s, peak %.2f GB\n',char(datetime('now')),pv_peak());
end
