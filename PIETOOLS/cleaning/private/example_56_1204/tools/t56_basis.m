function t56_basis(label)
% T56_BASIS(LABEL): the slack bases lpi_ineq declares for the two
% inequalities of the 'Q' form (settings of 43), for e2_dde and e3_dde, no
% solve: per space its degree specification and kept multi-indices; per
% basis operator of the plain term its space, multi-index (1 multiplier, 2
% lower, 3 upper integral, 0 a direction the space lacks), monomial count
% and largest exponent per coordinate of [theta_1..theta_nv, s^k].
% MMP, 12/04/2026.
here = fileparts(fileparts(mfilename('fullpath')));
diary(fullfile(here,'logs',[label '_diary.log']));
p = strsplit(path,pathsep);
p = p(startsWith(lower(p),lower('C:\Users\mpeet\OneDrive\Documents\GitHub\PIETOOLS')));
if ~isempty(p),  rmpath(p{:});  end
run(fullfile(here,'head','PIETOOLS','pietools_path_update.m'));
addpath(fullfile(here,'tools'));
evalin('base','silent_initialize_pde = true;');
for nv = [2 3]
    [PDE_t,st] = feval(sprintf('e%d_dde',nv),0,{});
    st.sop.deg_Q{nv} = [1 2 2];     st.lpi.ineq.dD = 0;     st.lpi.ineq.cap_inc = 'auto';
    PDE = initialize_PIETOOLS_PDE(PDE_t,true);  PIE = convert_PIETOOLS_PDE(PDE);   PIE = exec_pie(PIE);
    st = exec_sop_settings(st);     tl = exec_tools(PIE,st);    st.sop = tl.sop;
    eppos = tl.eppos;   if ~isempty(st.sop.eppos_stab),  eppos(:) = st.sop.eppos_stab;  end
    Tm = PIE.T;     Am = PIE.A;
    prog = lpiprogram(PIE.vars(:,1),PIE.vars(:,2),PIE.dom,st);
    [prog,Qm] = lpivar(prog,Tm,st.sop.deg_Q{nv});
    Pm = 0.5*(Tm'*Qm + Qm'*Tm);     Dm = Am'*Qm + Qm'*Am;
    side = {'P',Pm - min(eppos(min(2,end):end))*(Tm'*Tm),tl.capfor(Pm); 'D',-Dm,tl.capfor(Dm)};
    for s = 1:2
        o = struct('dw',0,'margin',st.sop.margin,'cap',side{s,3});
        [~,~,li] = lpi_ineq(prog,side{s,2},o);
        fprintf('=== nv %d, %s inequality: vars {%s}, cap [%s], D [%s], w [%s], Dmin [%s], Dmax [%s], Mdeg [%s], cap_inc [%s], N [%s]\n', ...
            nv,side{s,1},strjoin(li.degrees.vars,','),num2str(li.cap),num2str(li.degrees.D),num2str(li.degrees.w), ...
            num2str(li.degrees.Dmin),num2str(li.degrees.Dmax),num2str(li.degrees.Mdeg),num2str(li.degrees.cap_inc),num2str(li.N));
        for k = 1:numel(li.deg)
            d = li.deg{k};  f = fieldnames(d);  str = '';
            for i = 1:numel(f),  str = [str sprintf(' %s=[%s]',f{i},num2str(d.(f{i})(:)'))]; end %#ok<AGROW>
            inc = li.include{k};    if isempty(inc),  incs = 'all';  else,  incs = mat2str(inc);  end
            fprintf('  space %d deg:%s; include %s\n',k,str,incs);
        end
        BL = li.direct.basis_list;  E = li.direct.E;
        for b = 1:size(BL,1)
            fprintf('  basis %2d: space %d alpha [%s]  %4d monomials, max exponents [%s]\n',b,BL(b,1), ...
                num2str(BL(b,2:end)),size(E{b},1),num2str(max(E{b},[],1)));
        end
    end
end
diary off
end
