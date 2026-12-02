function plate_jagt(label)
% PLATE_JAGT(LABEL): the clamped-plate example of D. Jagt (script
% original/PlateEq_PIE2PDE.m, option 1: w1 = w_t, w2 = w, both of order
% [4;4], w, w_t and their normal derivatives zero on every edge, structural
% damping alp = 0.3) through PIETOOLS_stability 'Q', the LPI of
% original/PIETOOLS_PIE2PDE_stability_2D_Top.m, with the settings of
% original/settings_PIETOOLS_stripped_2D_PIE2PDE_PlateEq_Top.m translated
% to lpisettings (12/01/2026; README.md). LABEL = '<variant>[_<variant>...]':
%   tr      the translation: stripped, deg_Q 3 (LF_deg: degree 3 in each
%           variable), psatz 'none' (no Psatz term in the old file), eppos
%           1e-4, epneg 0, MOSEK, simplify, one solve (max_raise_Q 0);
%   dD0     lift at the support minimum (lpi.ineq.dD 0; the tier has 1);
%   q1      deg_Q 1 (the tier entry) in place of 3;
%   ep<k>   epneg = k (e.g. ep5);   al2  alp = 0.2 (the paper);
%   faces1  the tier psatz 'faces1' in place of 'none';
%   r1      max_raise_Q 1.
% Diary <LABEL>_diary.log beside this file; row PLATE at the end.
here = fileparts(mfilename('fullpath'));
diary(fullfile(here,[label '_diary.log']));
root = 'C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS';
if ~ispc,   root = '/scratch/mpeet/pietools/nd1130/PIETOOLS';   end
if isempty(which('poslpivar')),  run(fullfile(root,'pietools_path_update.m'));  end
warning('off','sopvar:noncanonicalMultiplier');   warning('off','sdopvar:noncanonicalMultiplier');
fprintf('--- plate_jagt %s (%s)\n',label,datestr(now,'yyyy-mm-dd HH:MM:SS'));
v = strsplit(label,'_');
% The plate, as option 1 of the script
alp = 0.3;  if any(strcmp(v,'al2')),  alp = 0.2;  end
pvar s1 s2 t
clear stateNameGenerator
dom = [0,1;0,1];
w1 = pde_var(1,[s1;s2],dom,[4;4]);
w2 = pde_var(1,[s1;s2],dom,[4;4]);
PDE = [diff(w1,t)==-diff(w2,s1,4)-2*diff(w2,[s1;s2],[2;2])-diff(w2,s2,4)+alp*(diff(w1,s1,2)+diff(w1,s2,2));
       diff(w2,t)==w1;
       subs([w1;w2;diff([w1;w2],s1)],s1,dom(1,1))==0;
       subs([w1;w2;diff([w1;w2],s1)],s1,dom(1,2))==0;
       subs([w1;w2;diff([w1;w2],s2)],s2,dom(2,1))==0;
       subs([w1;w2;diff([w1;w2],s2)],s2,dom(2,2))==0];
t0 = tic;   PDE = initialize(PDE);  PIE = convert(PDE);    tconv = toc(t0);
% The settings: the translation, then the variants
st = lpisettings('stripped');
st.sop.deg_Q{2} = 3;                % LF_deg: degs_1d = [0,3,3,6], degree 3 in each variable
st.lpi.ineq.psatz{2} = 'none';      % LF_use_psatz = 0, diff_opts.psatz = 0
st.sop.max_raise_Q = 0;             % one solve, as the old executive
st.eppos = 1e-4;    st.epneg = 0;   % settings.eppos = 1e-4*ones(4,1); epneg = 0
st.sos_opts.solver = 'mosek';   st.sos_opts.simplify = true;
for k = 1:numel(v)
    switch v{k}
        case 'tr'
        case 'dD0',     st.lpi.ineq.dD = 0;
        case 'q1',      st.sop.deg_Q{2} = 1;
        case 'faces1',  st.lpi.ineq.psatz{2} = 'faces1';
        case 'r1',      st.sop.max_raise_Q = 1;
        case 'al2'
        otherwise
            if startsWith(v{k},'ep'),   st.epneg = str2double(v{k}(3:end));
            else,   error('plate_jagt:variant','Unknown variant %s.',v{k});   end
    end
end
st.sop.verbose = true;
t0 = tic;   status = 'ERR';     nx = NaN;   m = NaN;   eta = NaN;
try
    [~,~,info] = PIETOOLS_stability(PIE,st,'Q');
    status = info.status;   nx = info.shape.nx;     m = info.shape.m;   eta = info.hist(end).eta;
catch ME
    fprintf('%s\n',getReport(ME,'basic','hyperlinks','off'));
end
fprintf('PLATE %s: alp %g, epneg %g, %s, eta %.2g, nx %d, m %d, convert %.1f s, stability %.1f s\n', ...
    label,alp,st.epneg,status,eta,nx,m,tconv,toc(t0));
diary off
end
