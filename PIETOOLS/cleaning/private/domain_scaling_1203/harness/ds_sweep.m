function ds_sweep(H,fam,out,tier,domsin)
% DS_SWEEP(H,FAM,OUT,TIER,DOMSIN) the sweep FAM on the export H, each case in
% versions a, b, c (DS_ROW), rows appended to results/OUT.csv. TIER '' or
% 'default' takes the default settings of the executive, else
% lpisettings(TIER) (with sos_opts.simplify 1 in two or more variables, as
% the defaults). DOMSIN (optional, cell) replaces the domains of the family.
%   'D'   stability, Dirichlet heat, 17 intervals (shifts of [0,1], scalings,
%         both), lam/lam* in {0.5, 0.9, 0.99, 1.01, 1.1, 1.5};
%   'R'   stability, heat with a Robin end, 5 intervals, lam/lam* in {0.5,
%         0.9, 0.99, 1.01, 1.1};
%   'G'   L2 gain, Dirichlet heat with input w(t) and output int u, 10
%         intervals, lam/lam* in {0, 0.5, 0.9};
%   'D2'  stability, 2-D Dirichlet heat, 4 rectangles, lam/lam* in {0.5,
%         0.9, 1.1}.
% MMP, 12/03/2026.
if nargin<4 || isempty(tier),   tier = 'default';   end
ds_setup(H);
st = [];
if ~strcmp(tier,'default')      % 'name' or 'name+solver', e.g. 'heavy+sedumi'
    tn = strsplit(tier,'+');
    st = lpisettings(tn{1});
    if numel(tn)>1,         st.sos_opts.solver = tn{2};     end
    if strcmp(fam,'D2'),    st.sos_opts.simplify = 1;   end
end
outf = fullfile(fileparts(mfilename('fullpath')),'..','results',[out,'.csv']);
switch fam
    case 'D'
        exe = 'stab';
        doms = {[0 1],[0.5 1.5],[1 2],[2 3],[3 4],[5 6],[10 11],[20 21], ...
                [0 0.1],[0 0.5],[0 2],[0 5],[0 10],[0 20], [1 3],[5 10],[-6 -5]};
        rats = [0.5 0.9 0.99 1.01 1.1 1.5];
    case 'R'
        exe = 'stab';
        doms = {[0 2],[1 3],[5 7],[10 12],[0 10]};
        rats = [0.5 0.9 0.99 1.01 1.1];
    case 'G'
        exe = 'hinf';
        doms = {[0 1],[1 2],[2 3],[5 6],[10 11],[0 0.1],[0 2],[0 10],[1 3],[5 10]};
        rats = [0 0.5 0.9];
    case 'D2'
        exe = 'stab';
        doms = {[0 1;0 1],[0 2;1 2],[2 3;3 5],[5 6;5 6]};
        rats = [0.5 0.9 1.1];
    otherwise
        error('ds_sweep:fam','Unknown family %s.',fam);
end
if nargin>=5 && ~isempty(domsin),   doms = domsin;  end
sk = fam;   if strcmp(fam,'G'),  sk = 'D';  end     % lam* from the Dirichlet heat
n = 0;
for i = 1:numel(doms)
    dom = doms{i};
    [~,tr] = ds_lamstar(sk,dom);
    for r = rats
        lam = r*tr;     n = n + 1;
        for v = {'a','b','c'}
            tag = sprintf('%s%s-%03d%s',fam,tier(1),n,v{1});
            row = ds_row(exe,fam,dom,lam,v{1},st,tag);
            row.note = strtrim([tier,' ',row.note]);
            ds_write(outf,row);
        end
    end
    fprintf('## %s domain %d of %d done %s, peak %.2f GB\n',fam,i,numel(doms),char(datetime('now')),ds_peak());
end
fprintf('## ds_sweep %s done %s, peak %.2f GB\n',fam,char(datetime('now')),ds_peak());
end

function [d,ls] = ds_lamstar(kind,dom)
% the stability threshold lam* of the family on DOM (as DS_SYS)
d = dom;    L = dom(:,2) - dom(:,1);
switch kind
    case 'D',   ls = pi^2/L^2;
    case 'R',   f = @(k) k.*cos(k*L) + sin(k*L);
                k = fzero(f,[pi/(2*L)*(1+1e-12), pi/L*(1-1e-12)]);  ls = k^2;
    case 'D2',  ls = pi^2*(1/L(1)^2 + 1/L(2)^2);
end
end
