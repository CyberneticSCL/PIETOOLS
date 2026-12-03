function T = cr_summary()
% T = CR_SUMMARY() collects every run of the reach study (results/*.mat
% written by CR_RUN) into a table, adds the peak GPU memory above the idle
% level and the peak MATLAB working set over each run's time window (from
% results/gpu.log and results/ram.log), and writes results/summary.tsv.
here = fileparts(mfilename('fullpath'));
res = fullfile(here,'results');
F = dir(fullfile(res,'*.mat'));
rows = {};
for k = 1:numel(F)
    s = load(fullfile(res,F(k).name));
    if isfield(s,'row'),  rows{end+1} = s.row;  end %#ok<AGROW>
end
G = readlog(fullfile(res,'gpu.log'));       % epoch, MiB, util, WSL MB
% gpu.log is stamped in UTC (WSL date +%s); the rows (posixtime of an
% unzoned datetime) and ram.log (PowerShell 5.1 -UFormat %s) in local time
% read as UTC: shift gpu.log onto their clock
G(:,1) = G(:,1) + round(posixtime(datetime('now')) - posixtime(datetime('now','TimeZone','UTC')));
R = readlog(fullfile(res,'ram.log'));       % epoch, free GB, then pid:GB pairs (parsed below)
gidle = median(G(G(:,3)==0 | G(:,3)<=2,2),'omitnan');  if isnan(gidle), gidle = min(G(:,2)); end
names = {};  for k = 1:numel(rows),  names = union(names,fieldnames(rows{k}),'stable');  end
T = cell2table(cell(numel(rows),numel(names)),'VariableNames',names);
for k = 1:numel(rows)
    r = rows{k};
    for j = 1:numel(names)
        if isfield(r,names{j}),  T{k,j} = {r.(names{j})};  else,  T{k,j} = {NaN};  end
    end
    if isfield(r,'t_end')
        w = G(:,1) >= r.t_start & G(:,1) <= r.t_end;
        T.gpu_peak_MiB(k) = {max([G(w,2)-gidle; 0])};
        T.wsl_peak_MB(k)  = {max([G(w,4); 0])};
        T.ram_peak_GB(k)  = {rampeak(fullfile(res,'ram.log'),r.t_start,r.t_end)};
    end
end
T = sortrows(T,'t_start');
writetable(T,fullfile(res,'summary.tsv'),'FileType','text','Delimiter','\t');
end

function A = readlog(f)
% the leading numeric columns of a sampler log (comma or space separated)
A = zeros(0,4);
if ~exist(f,'file'),  return;  end
txt = fileread(f);  L = splitlines(strtrim(txt));
for i = 1:numel(L)
    v = sscanf(strrep(L{i},',',' '),'%f')';
    if numel(v) >= 2,  v(end+1:4) = NaN;  A(end+1,:) = v(1:4);  end %#ok<AGROW>
end
end

function p = rampeak(f,t0,t1)
% the largest working set (GB) of any MATLAB batch process in [t0,t1]
p = NaN;
if ~exist(f,'file'),  return;  end
L = splitlines(strtrim(fileread(f)));
for i = 1:numel(L)
    tok = strsplit(strtrim(L{i}));
    if numel(tok) < 3,  continue;  end
    t = str2double(tok{1});
    if t < t0 || t > t1,  continue;  end
    for j = 3:numel(tok)
        g = sscanf(tok{j},'%*d:%f');
        if ~isempty(g),  p = max([p g]);  end
    end
end
end
