function ue_blocks(H,BL,out,what)
% UE_BLOCKS(H,BL,OUT,WHAT) the library regression of the unit-box edit on the
% tree H, with the harness of testing_codes/private/baselines/
% 2026-11-18_studies/private copied to the folder BL (BLOCKCHECK, LIBCHECK
% and blocks/; the folder of a 'private' name cannot be added to the path):
%   WHAT 'blocks'  every block of the DDE and NDS/DDF libraries through
%                  PIETOOLS_DDE and PIETOOLS_DDF (BLOCKCHECK), rows to
%                  results/<OUT>_blocks.csv; the PIEs of delay systems have
%                  their delay variables on [-tau, 0];
%   WHAT 'lib'     the PDE library examples whose domains are not [0,1]^n
%                  (results/ue_lib_cases.csv) as the library runs them
%                  (LIBCHECK), rows to results/<OUT>_lib.csv.
% MMP, 12/03/2026.
ds_setup(H);
addpath(BL);
res = fullfile(fileparts(mfilename('fullpath')),'..','results');
switch what
    case 'blocks'
        dde = arrayfun(@(k) sprintf('DDE%02d',k),1:26,'UniformOutput',false);
        nds = {'DDF01','DDF03','NDS01','NDS02','NDS03','NDS04','NDS05','NDS07','NDS08','NDS09','NDS10','NDS11','NDS12'};
        blockcheck('DDE',dde,fullfile(res,[out,'_blocks.csv']));
        blockcheck('NDSDDF',nds,fullfile(res,[out,'_blocks.csv']));
    case 'lib'
        libcheck(fullfile(res,'ue_lib_cases.csv'),fullfile(res,[out,'_lib.csv']));
end
fprintf('## ue_blocks %s %s done %s, peak %.2f GB\n',out,what,char(datetime('now')),ds_peak());
end
