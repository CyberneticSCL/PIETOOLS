function pdj_ineq_count(tree)
% PDJ_INEQ_COUNT(TREE): the sizes of the two slack operators that the
% 'lpi_ineq' variant (settings(1,'lpi_ineq')) declares, without declaring
% them. Follows PIETOOLS_PIE2PDE_stability_2D_Top and lpi_ineq_2d_alt up to
% their poslpivar_2d calls: Pop = T'Q (then -D), clean_opvar,
% get_eq_opts_2D, degs = degbalance_alt(Pop,opts); then counts the
% monomials poslpivar_2d builds from degs (pdj_build_monoms,
% pdj_reduce_joint_degs: the routines of master poslpivar_2d) on the blocks
% the options keep, for a 2-component state. MMP, 12/03/2026.
if nargin<1,  tree = 'master';  end
pdj_path(false,tree);
ztol = 1e-12;
pvar s1 s2 t
clear stateNameGenerator
dom = [0,1;0,1];    alp = 0.3;      % the script, option 1
w1 = pde_var(1,[s1;s2],dom,[4;4]);
w2 = pde_var(1,[s1;s2],dom,[4;4]);
PDE = [diff(w1,t)==-diff(w2,s1,4)-2*diff(w2,[s1;s2],[2;2])-diff(w2,s2,4)+alp*(diff(w1,s1,2)+diff(w1,s2,2));
       diff(w2,t)==w1;
       subs([w1;w2;diff([w1;w2],s1)],s1,dom(1,1))==0;
       subs([w1;w2;diff([w1;w2],s1)],s1,dom(1,2))==0;
       subs([w1;w2;diff([w1;w2],s2)],s2,dom(2,1))==0;
       subs([w1;w2;diff([w1;w2],s2)],s2,dom(2,2))==0];
PDE = initialize(PDE);  PIE = convert(PDE);     PIE = initialize(PIE);
Top = PIE.T;    Aop = PIE.A;
st = settings_PIETOOLS_stripped_2D_PIE2PDE_PlateEq_Top(1,'lpi_ineq');
assert(st.LF_use_ineq && st.use_lpi_ineq && all(st.LF_use_psatz==0) && all(st.diff_opts.psatz==0));
prog = lpiprogram(PIE.vars(:,1),PIE.vars(:,2),PIE.dom);
[prog,Qop] = lpivar_2d_new(prog,Top.dim,st.LF_deg,st.LF_opts);
fprintf('Q: %d dvars\n',numel(prog.decvartable));
count_slack('R (T''Q >= 0)',Top'*Qop,ztol);
Qop = Qop + 1e-4*Top;                           % eppos = 1e-4 on every space
Dop = clean_opvar(Aop'*Qop + Qop'*Aop,ztol);    % epneg = 0
count_slack('N (-D >= 0)',-Dop,ztol);
end

function count_slack(name,Pop,ztol)
Pop = opvar2dopvar2d(clean_opvar(Pop,ztol));
o.psatz = 0;    o.exclude = zeros(1,16);    o.sep = zeros(1,6);
o = get_eq_opts_2D(Pop,o,ztol);
degs = degbalance_alt(Pop,o);
[~,Pmax] = getdeg(Pop);
fprintf('%s: exclude [%s]\n',name,num2str(o.exclude(:)'));
lab = {'oo','oa','ob';'ao','aa','ab';'bo','ba','bb'};     % d2{i,j}: i over x, j over y
vn = {{'ss1';'ss2'},{'ss1';'tt1';'ss2'},{'ss1';'ss2';'tt2'},{'ss1';'tt1';'ss2';'tt2'}};
ex = [8 11 12; 9 13 15; 10 14 16];                        % exclude index of Z2{i,j} (poslpivar_2d order)
n = zeros(3,3);
for i = 1:3,  for j = 1:3
    if i==1 && j==1,  v = vn{1};  elseif j==1,  v = vn{2};  elseif i==1,  v = vn{3};  else,  v = vn{4};  end
    dk = pdj_reduce_joint_degs(degs.d2{i,j});
    if ~o.exclude(ex(i,j)),  n(i,j) = size(pdj_build_monoms(v,dk),1);  end
    if any(i==2:3) && any(j==2:3)
        fprintf('  P max degrees R22{%d,%d} = %s; d2{%d,%d} = %s -> %s %d monomials\n',i,j,mat2str(full(Pmax.R22{i,j})),i,j, ...
            mat2str(full(degs.d2{i,j})),lab{i,j},n(i,j));
    end
end,  end
G = 2*sum(n(:));
fprintf('%s: monomials per component %d; Gram %d; dvars (all G^2 entries) %.4g\n',name,sum(n(:)),G,G^2);
% Rows, lower bound: lpi_eq_2d(...,'symmetric') writes one row per
% (matrix entry, monomial) of the cells {1,1},{2,1},{1,2},{2,2},{3,2} of
% the slack minus Pop; the slack support contains that of Pop.
r = 0;
for c = [1 1; 2 1; 1 2; 2 2; 3 2]'
    X = Pop.R22{c(1),c(2)};
    if ~isempty(X) && any(X.C(:)),  r = r + size(X.degmat,1)*prod(size(X));  end
end
fprintf('%s: rows >= %d (monomials of the lower cells of Pop times 4 entries)\n',name,r);
end
