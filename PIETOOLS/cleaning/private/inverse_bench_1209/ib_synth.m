function ib_synth(name,outdir,variant)
% IB_SYNTH(NAME,OUTDIR) solves the synthesis LPI of case NAME (IB_CASES)
% with its executive and saves the PIE, the solved P and Z, gam and the
% solver status in OUTDIR/syn_NAME.mat. A failure is saved too (field err).
%
% DB, 12/09/2026: Initial coding.
% DB, 12/09/2026: VARIANT 'sep': the Lyapunov operator declared with
%   st.lpi.pos.patterns{1} = 'separable' (or sep = 1 in the old format):
%   one integral over [a,b], R1 = R2.

if nargin<3,    variant = '';   end
if nargin<2,    outdir = fullfile(fileparts(mfilename('fullpath')),'results');  end
if ~exist(outdir,'dir'),    mkdir(outdir);  end
R = struct('name',name,'err','','t_build',NaN,'t_syn',NaN,'gam',NaN,'status','', ...
           'PIE',[],'P',[],'Z',[],'G_exec',[],'st',[]);
try
    t0 = tic;   C = ib_cases(name);     R.t_build = toc(t0);
    R.PIE = C.PIE;  R.st = C.st;    R.case = rmfield(C,{'PIE','st'});
    st = C.st;  st.sop.verbose = false;
    if strcmp(variant,'sep')
        if isfield(st.lpi.pos,'len_com')
            st.lpi.pos.patterns{1} = 'separable';      % {a,b}: multiplier and full integral, R1 = R2
        else
            st.lpi.pos.sep = 1;
        end
        R.st = st;
    end
    t0 = tic;
    switch [C.exec '_' C.kind]
        case 'Hinf_ctrl',   [~,G,gam,P,Z,info] = PIETOOLS_Hinf_control(C.PIE,st);
        case 'Hinf_est',    [~,G,gam,P,Z,info] = PIETOOLS_Hinf_estimator(C.PIE,st);
        case 'H2_ctrl',     [~,G,gam,P,Z,~,info] = PIETOOLS_H2_control(C.PIE,st);
        case 'H2_est',      [~,G,gam,P,Z,~,info] = PIETOOLS_H2_estimator(C.PIE,st);
    end
    R.t_syn = toc(t0);
    R.gam = gam;    R.status = info.status;     R.P = P;    R.Z = Z;    R.G_exec = G;
catch ME
    R.err = getReport(ME,'basic');
end
save(fullfile(outdir,['syn_' name '.mat']),'R','-v7.3');
fprintf('IB_SYNTH %s: status %s, gam %.6g, t_syn %.1f s %s\n',name,R.status,R.gam,R.t_syn,R.err);
end
