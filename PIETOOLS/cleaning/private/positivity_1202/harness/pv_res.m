function R = pv_res()
% R = PV_RES() the folder of the results: the environment variable
% PV_RESULTS when set (one folder per executive version), else results/
% of the campaign. MMP, 12/02/2026.
R = getenv('PV_RESULTS');
if isempty(R),  R = fullfile(fileparts(mfilename('fullpath')),'..','results');   end
if ~exist(R,'dir'),     mkdir(R);   end
end
