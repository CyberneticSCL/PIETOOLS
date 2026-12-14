function ib_gain(name,outdir,cfgset,csvname)
% IB_GAIN(NAME,OUTDIR[,CFGSET]) recovers the gain of case NAME from the P
% and Z saved by IB_SYNTH, with each configuration of getController /
% getObserver ('inv' and 'qp' variants), and appends one row per
% configuration to OUTDIR/gain.csv:
%   case, dim, kind, config, ok, t (s), relres (residual ||Z - K P|| or
%   ||P L - Z|| relative to ||Z||, measured on the returned gain), dist
%   (||G - Gref||/||Gref||, Gref the high-accuracy 'inv' gain), degG (the
%   largest monomial degree of G), nnzG, maxre and gain_cl (1-D: the
%   largest real part of the closed-loop / error spectrum and the
%   numerical closed-loop H-infinity gain, Legendre N = 24), gam (the
%   synthesis bound), and the error message.
%
% DB, 12/09/2026: Initial coding.
% DB, 12/09/2026: config inv_gk (opts.inv1d = 'gk').
% DB, 12/09/2026: CSVNAME (default 'gain.csv'); config qp_auto (the new
%   default, adaptive degree); qp_default is the old default, monomial deg 4;
%   the warning qp_opvar:tol is recorded in the err column; gain_<name>.mat
%   is saved for CFGSET 'all' only.
% DB, 12/13/2026: config inv_gk removed (opts.inv1d no longer exists in
%   @opvar/inv: a separable 1-D P always takes the separable inverse).

if nargin<2 || isempty(outdir),  outdir = fullfile(fileparts(mfilename('fullpath')),'results');  end
if nargin<3,    cfgset = 'all';     end
if nargin<4,    csvname = 'gain.csv';   end
S = load(fullfile(outdir,['syn_' name '.mat']));  R = S.R;
csv = fullfile(outdir,csvname);
if ~exist(csv,'file')
    fid = fopen(csv,'w');
    fprintf(fid,'case,dim,kind,exec,config,ok,t,relres,dist,degG,nnzG,maxre,gain_cl,gam,status,err\n');
    fclose(fid);
end
if ~isempty(R.err) || isempty(R.P)
    row(csv,R,'synthesis',0,NaN,NaN,NaN,NaN,NaN,NaN,NaN,regexprep(R.err,'[\n,]',' '));
    return
end
dim = R.case.dim;   kind = R.case.kind;
P = R.P;    Z = R.Z;    PIE = R.PIE;
if strcmp(kind,'ctrl'),     f = @(o) getController(P,Z,o);
else,                       f = @(o) getObserver(P,Z,o);
end

% Configurations: name and options
cfg = {};
if dim==1
    cfg(end+1,:) = {'inv_ref',struct('method','inv','N',201,'tol',1e-10,'degmax',20)};
    cfg(end+1,:) = {'inv',struct('method','inv')};
    cfg(end+1,:) = {'inv_d4',struct('method','inv','deg',4)};
    cfg(end+1,:) = {'inv_d8',struct('method','inv','deg',8)};
    cfg(end+1,:) = {'qp_default',struct('method','qp','qp_basis','monomial','qp_deg',4)};   % the old default
    cfg(end+1,:) = {'qp_auto',struct('method','qp')};               % adaptive degree, legendre, container
    for d = [2 4 6 8 10 12]
        cfg(end+1,:) = {sprintf('qp_leg%d_cont',d),struct('method','qp','qp_basis','legendre','qp_deg',d)}; %#ok<AGROW>
        cfg(end+1,:) = {sprintf('qp_leg%d_apply',d),struct('method','qp','qp_basis','legendre','qp_deg',d,'qp_assembly','apply')}; %#ok<AGROW>
    end
else
    cfg(end+1,:) = {'inv_ref',struct('method','inv','tol',1e-12,'degmax',20,'nq',60)};
    cfg(end+1,:) = {'inv',struct('method','inv')};
    cfg(end+1,:) = {'inv_d4',struct('method','inv','deg',4)};
    cfg(end+1,:) = {'qp_default',struct('method','qp','qp_basis','monomial','qp_deg',4)};
    cfg(end+1,:) = {'qp_auto',struct('method','qp')};
    for d = [2 4 6 8]
        cfg(end+1,:) = {sprintf('qp_leg%d_cont',d),struct('method','qp','qp_basis','legendre','qp_deg',d)}; %#ok<AGROW>
    end
    for d = [2 4 6]
        cfg(end+1,:) = {sprintf('qp_leg%d_apply',d),struct('method','qp','qp_basis','legendre','qp_deg',d,'qp_assembly','apply')}; %#ok<AGROW>
    end
end
if ~strcmp(cfgset,'all'),   cfg = cfg(ismember(cfg(:,1),cfgset),:);   end

Gref = [];  nZ = ib_colnorm(adjf(Z,kind));
G_all = struct();
for c = 1:size(cfg,1)
    cn = cfg{c,1};  o = cfg{c,2};
    t = NaN;  rr = NaN;  dd = NaN;  dg = NaN;  nn = NaN;  mr = NaN;  gc = NaN;  ok = 0;  em = '';
    try
        lastwarn('');
        t0 = tic;   [G,~,gi] = f(o);   t = toc(t0);    ok = 1;
        [~,wid] = lastwarn();
        if strcmp(wid,'qp_opvar:tol'),  em = 'warn qp_opvar:tol';  end
        if isfield(gi,'qp'),  em = [em ' degs ' strjoin(cellfun(@(q) num2str(q.deg),gi.qp,'uni',0),'/')];  end
        G_all.(cn) = G;
        % residual of the returned gain
        if strcmp(kind,'ctrl'),     E = G*P - Z;    else,   E = P*G - Z;    end
        rr = ib_colnorm(adjf(E,kind))/nZ;
        if strcmp(cn,'inv_ref'),    Gref = G;   end
        if ~isempty(Gref) && ~strcmp(cn,'inv_ref')
            dd = ib_colnorm(adjf(G-Gref,kind))/ib_colnorm(adjf(Gref,kind));
        end
        [dg,nn] = ib_deg(G);
        if dim==1,  [mr,gc] = ib_closed(PIE,G,kind);    end
    catch ME
        em = [em ' ' regexprep(ME.message,'[\n,]',' ')];
    end
    row(csv,R,cn,ok,t,rr,dd,dg,nn,mr,gc,em);
    fprintf('IB_GAIN %s %-16s ok %d t %8.2f relres %.3e dist %.3e deg %g maxre %.4g gain %.4g (gam %.4g) %s\n', ...
            name,cn,ok,t,rr,dd,dg,mr,gc,R.gam,em);
end
if strcmp(cfgset,'all'),  save(fullfile(outdir,['gain_' name '.mat']),'G_all','-v7.3');  end
end


function E = adjf(E,kind)
% E with input R^q: the controller residual X -> R^nu is transposed.
if strcmp(kind,'ctrl'),     E = E';     end
end

function row(csv,R,cn,ok,t,rr,dd,dg,nn,mr,gc,em)
c = R.case;
fid = fopen(csv,'a');
fprintf(fid,'%s,%d,%s,%s,%s,%d,%.4g,%.4e,%.4e,%g,%g,%.6g,%.6g,%.6g,%s,%s\n', ...
        R.name,c.dim,c.kind,c.exec,cn,ok,t,rr,dd,dg,nn,mr,gc,R.gam,R.status,em);
fclose(fid);
end
