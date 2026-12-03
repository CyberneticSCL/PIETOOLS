function pv_C(H,parts,tiers,kmax,mode,nstep,deltas)
% PV_C(H,PARTS,TIERS,KMAX,MODE,NSTEP) phases C and E of PLAN.md on the
% export H: for each tier in TIERS and each family in PARTS (PV_FAM), the
% first KMAX cases (default all), in MODE 'bisect' (default: PV_BISECT with
% NSTEP steps, default 10; rows to results/C_<fam>.csv, probes to
% results/Cprobe_<fam>.csv) or 'sweep' (PV_SWEEP at the offsets of phase A;
% rows to results/E_<fam>.csv; DELTAS, default those of phase A).
% A tier is a name of LPISETTINGS with optional variants after '@':
% 'light@sedumi' (sos_opts.solver 'sedumi'), '@nowitness' (sop.witness
% false), '@noraise' (sop.max_raise 0), '@verbose' (sop.verbose true),
% '@N<k>' (sop.N_cheb k, the degree of the witness).
% MMP, 12/02/2026.
if nargin<4 || isempty(kmax),   kmax = Inf;     end
if nargin<5 || isempty(mode),   mode = 'bisect';    end
if nargin<6 || isempty(nstep),  nstep = 10;     end
pv_setup(H);
here = fileparts(mfilename('fullpath'));
if nargin<7 || isempty(deltas),     deltas = [-0.1 -1e-2 -1e-3 -1e-5 1e-5 1e-3 1e-2 0.1];  end
for tt = tiers
    tier = tt{1};   parts_t = strsplit(tier,'@');
    st = lpisettings(parts_t{1});   st.sop.verbose = false;
    for v = parts_t(2:end)
        switch v{1}
            case 'sedumi',      st.sos_opts.solver = 'sedumi';
            case 'nowitness',   st.sop.witness = false;
            case 'noraise',     st.sop.max_raise = 0;
            case 'verbose',     st.sop.verbose = true;
            otherwise
                if ~isempty(regexp(v{1},'^N\d+$','once'))   % witness degree
                    st.sop.N_cheb = str2double(v{1}(2:end));
                else
                    error('pv_C:variant','Unknown variant %s.',v{1});
                end
        end
    end
    for p = parts
        fam = p{1};
        fprintf('\n######## %s %s (%s) %s\n',mode,fam,tier,char(datetime('now')));
        cs = pv_fam(fam);
        for k = 1:min(kmax,numel(cs))
            if strcmp(mode,'bisect')
                [row,probes] = pv_bisect(fam,cs(k).name,cs(k).P,cs(k).truth,st,tier,nstep);
                pv_write(fullfile(pv_res(),sprintf('C_%s.csv',fam)),row);
                pv_write(fullfile(pv_res(),sprintf('Cprobe_%s.csv',fam)),probes);
            else
                rows = pv_sweep(fam,cs(k).name,cs(k).P,cs(k).truth,deltas,st,tier);
                pv_write(fullfile(pv_res(),sprintf('E_%s.csv',fam)),rows);
            end
        end
        fprintf('######## %s %s (%s) done %s, peak %.2f GB\n',mode,fam,tier,char(datetime('now')),pv_peak());
    end
end
end
