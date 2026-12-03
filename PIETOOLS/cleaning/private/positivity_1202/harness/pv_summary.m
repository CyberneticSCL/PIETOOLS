function pv_summary()
% PV_SUMMARY() reads results/*.csv of the verification of
% PIETOOLS_positivity and writes results/summary.md: per family the
% verdicts and the certified and refuted counts by offset (phases A, E, D),
% the residual bound ratios (I1), the bisection gaps by tier (C), with
% time, memory and size. No PIETOOLS code is called.
% MMP, 12/02/2026.
here = fileparts(mfilename('fullpath'));
R = pv_res();
fid = fopen(fullfile(R,'summary.md'),'w');
c = onCleanup(@() fclose(fid));
out = @(varargin) fprintf(fid,varargin{:});
out('# Summary of results/*.csv – %s\n\n',char(datetime('now')));

% Sweeps: A_*, E_*, D_*
fs = [dir(fullfile(R,'A_*.csv')); dir(fullfile(R,'E_*.csv')); dir(fullfile(R,'D_*.csv'))];
fs = fs(~contains({fs.name},'prefix'));
out('## Sweeps (phases A, D, E)\n\n');
out('| file | tier | runs | UNSOUND | TOL | WITNESS-WRONG | POP-NEG | ERROR | certified d<0 | certified d>0 | refuted d>0 | refuted d<0 | max res | median t (s) | max t (s) | max ndv | peak GB |\n');
out('|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|\n');
for f = fs'
    T0 = readtable(fullfile(R,f.name),'Delimiter',',','TextType','string');
    if height(T0)==0,   continue,   end
    for tier = unique(string(T0.tier))'
        T = T0(string(T0.tier)==tier,:);
        d = offsets(T.name);    v = string(T.verdict);
        cert = T.certified==1;  ref = T.refuted==1;
        out('| %s | %s | %d | %d | %d | %d | %d | %d | %d/%d | %d/%d | %d/%d | %d/%d | %.1e | %.2g | %.3g | %d | %.2f |\n', ...
            f.name,tier,height(T),sum(startsWith(v,"UNSOUND")),sum(startsWith(v,"TOL")),sum(v=="WITNESS-WRONG"),sum(contains(v,"POP-NEG")), ...
            sum(v=="ERROR"),sum(cert & d<0),sum(d<0),sum(cert & d>0),sum(d>0),sum(ref & d>0),sum(d>0), ...
            sum(ref & d<0),sum(d<0),max(T.res,[],'omitnan'),median(T.t,'omitnan'),max(T.t), ...
            max(T.ndv,[],'omitnan'),max(T.peakGB,[],'omitnan'));
    end
end
% Offsets of the UNSOUND rows
out('\n### UNSOUND rows by offset\n\n');
for f = fs'
    T = readtable(fullfile(R,f.name),'Delimiter',',','TextType','string');
    if height(T)==0,    continue,   end
    u = startsWith(string(T.verdict),"UNSOUND");
    if any(u)
        d = offsets(T.name);    [g,~,j] = unique(d(u));
        out('- %s: %s\n',f.name,strjoin(arrayfun(@(k) sprintf('d = %+g: %d',g(k),sum(j==k)),1:numel(g),'UniformOutput',false),', '));
    end
end

% I1
fi = dir(fullfile(R,'I1_*.csv'));
if ~isempty(fi)
    out('\n## Residual bounds (I1)\n\n| fam | certified at d>0 | max viol | max viol/B | max viol/scale | max B/scale |\n|---|---|---|---|---|---|\n');
    T = readtable(fullfile(R,fi(1).name),'Delimiter',',','TextType','string');
    for fam = unique(T.fam)'
        s = T(T.fam==fam & T.certified==1 & T.viol>0,:);
        a = T(T.fam==fam & T.certified==1,:);
        out('| %s | %d | %.3g | %.3g | %.3g | %.3g |\n',fam,height(s),max([s.viol;NaN]),max([s.ratio;NaN]), ...
            max([s.viol./s.scale;NaN]),max([a.B./a.scale;NaN]));
    end
end

% Bisection
fc = dir(fullfile(R,'C_*.csv'));
if ~isempty(fc)
    out('\n## Largest certified margin (C): gap = lam - EP*\n\n| fam | tier | cases | not certified at lam-4W | median gap | max gap | unsound probes | median t (s) | max ndv | peak GB |\n|---|---|---|---|---|---|---|---|---|---|\n');
    for f = fc'
        T = readtable(fullfile(R,f.name),'Delimiter',',','TextType','string');
        for tier = unique(T.tier)'
            s = T(T.tier==tier,:);
            out('| %s | %s | %d | %d | %.3g | %.3g | %d | %.3g | %d | %.2f |\n',s.fam(1),tier,height(s), ...
                sum(isnan(s.epstar)),median(s.gap,'omitnan'),max(s.gap),sum(s.unsound), ...
                median(s.t),max(s.ndv,[],'omitnan'),max(s.peakGB));
        end
    end
end
fprintf('pv_summary: %s\n',fullfile(R,'summary.md'));
end

function d = offsets(names)
% The offset d of each case name '... d<+-x> ...' (NaN when absent)
tok = regexp(cellstr(names),' d([+-][0-9.e+-]+)','tokens','once');
d = NaN(numel(tok),1);
for i = 1:numel(tok),   if ~isempty(tok{i}),    d(i) = str2double(tok{i}{1});   end,    end
end
