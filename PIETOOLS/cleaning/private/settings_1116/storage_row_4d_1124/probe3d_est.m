function probe3d_est(label)
% PROBE3D_EST(LABEL) the 3-variable Dirichlet heat equation of
% probe4d_pipe through the first attempt of PIETOOLS_stability 'P':
% storage, composition, and the certificate estimate that lpi_ineq prints
% before its build (the runner stops the run at that line). LABEL:
%   est_old      light with len_com removed from lpi.pos: pos_row falls
%                back to the settings_nd rule of 10/29 (int 1, mult 0,
%                joint 2), the storage of the 10/30 and 11/09 3-D solves;
%   est_<tier>   the tier as shipped (stripped, light, heavy);
%   est_cap1     light with the 3-D storage cap [1 1 1] (theta_k + s_k
%                <= 1 per direction) in place of Inf.
here = fileparts(mfilename('fullpath'));
diary(fullfile(here,[label '_diary.log']));
root = 'C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS';
if isempty(which('poslpivar')),  run(fullfile(root,'pietools_path_update.m'));  end
warning('off','sopvar:noncanonicalMultiplier');
warning('off','sdopvar:noncanonicalMultiplier');
fprintf('--- %s (%s)\n',label,datestr(now,'yyyy-mm-dd HH:MM:SS'));
n = 3;
nm = arrayfun(@(k) sprintf('s%d',k),1:n,'UniformOutput',false);
s = polynomial(nm(:));
clear stateNameGenerator
x = pde_var(s,repmat([0 1],n,1));
rhs = diff(x,s(1),2);
for k = 2:n,    rhs = rhs + diff(x,s(k),2);    end
rhs = rhs + x;
PDE = diff(x,'t')==rhs;
for k = 1:n,    PDE = [PDE; subs(x,s(k),0)==0; subs(x,s(k),1)==0];    end
PIE = exec_pie(convert_PIETOOLS_PDE(PDE));
tier = 'light';
switch label
    case 'est_old',         rm = true;      capv = [];
    case 'est_cap1',        rm = false;     capv = [1 1 1];
    otherwise,              rm = false;     capv = [];    tier = label(5:end);
end
st = lpisettings(tier);
if rm,                  st.lpi.pos = rmfield(st.lpi.pos,'len_com');     end
if ~isempty(capv),      st.lpi.pos.cap{3} = capv;                      end
st = exec_sop_settings(st);
tl = exec_tools(PIE,st);    st.sop = tl.sop;
prog = lpiprogram(PIE.vars(:,1),PIE.vars(:,2),PIE.dom,st);
Tm = PIE.T;     Am = PIE.A;
t0 = tic;
[prog,Pm] = tl.storage(prog,Tm,'out');
Pm = Pm + tl.eye(1,tl.eppos);
fprintf('%s storage %.1f s, %d dvars\n',label,toc(t0),size(prog.decvartable,1));
t0 = tic;   Dm = Tm'*Pm*Am + Am'*Pm*Tm;    fprintf('%s D composed %.1f s\n',label,toc(t0));
o = struct('like',Pm,'dw',st.sop.dw_feas,'margin',st.sop.margin,'cap',tl.capfor(Dm));
fprintf('%s lpi_ineq: dw %d, cap %s\n',label,o.dw,mat2str(o.cap));
[p3,~,li] = lpi_ineq(prog,-Dm,o);
fprintf('%s slack built, %d dvars in the program\n',label,size(p3.decvartable,1));
diary off
end
