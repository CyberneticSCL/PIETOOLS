% SRCH_RUN: one session of ex_search on the catalog keys SRCH_KEYS (comma-
% separated) under the tag SRCH_TAG, from starts_1202.csv, in the srch1202
% tree on Sol (MMP, 12/02/2026; README.md). The a posteriori check is on
% (opts.post, the gate of 11/20); the session stops after SRCH_STOPMIN
% minutes, below the Slurm limit; the m cap of a build is SRCH_MCAP.
H = '/scratch/mpeet/pietools/srch1202/PIETOOLS/testing_codes/private/baselines/2026-11-18_studies/private';
tag = getenv('SRCH_TAG');   keys = strsplit(getenv('SRCH_KEYS'),{',','+'});   % sbatch --export splits at commas: separate keys by +
mcap = str2double(getenv('SRCH_MCAP'));         if isnan(mcap),     mcap = 45000;   end
stopmin = str2double(getenv('SRCH_STOPMIN'));   if isnan(stopmin),  stopmin = 60;   end
ndvcap = str2double(getenv('SRCH_NDVCAP'));   if isnan(ndvcap),   ndvcap = 3e6;   end
starts = getenv('SRCH_STARTS');   if isempty(starts),  starts = 'starts_1202.csv';   end
cd(H);  lb_setup();
addpath('/scratch/mpeet/pietools/solvers/mosek/11.0/toolbox/r2019b');
fprintf('## srch_run %s: keys %s; mcap %d; stopmin %d; %s | %s\n',tag,strjoin(keys,' '),mcap,stopmin, ...
    which('PIETOOLS_stability'),which('mosekopt'));
ex_search(['/scratch/mpeet/pietools/srch1202/' starts],tag,struct('post',true, ...
    'stopmin',stopmin,'rowmin',stopmin,'statedir',['_' tag],'keys',{keys},'mcap',mcap,'ndvcap',ndvcap));
