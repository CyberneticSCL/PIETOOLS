function pdj_count()
% PDJ_COUNT: the number of monomials of each of the nine 2-D blocks of the
% degree tables of settings_PIETOOLS_stripped_2D_PIE2PDE_PlateEq_Top(1)
% (D. Jagt), counted with the build_monoms and reduce_joint_degs of
% poslpivar_2d at origin/master (copied as pdj_build_monoms,
% pdj_reduce_joint_degs), and the Gram sizes these give for a 2-D state of
% 2 components (the plate PIE: Top.dim = [0 0;0 0;0 0;2 2]). Also the
% table of line 157 as presumably intended (d2{3,3} = d2{2,2}).
% MMP, 12/03/2026.
pdj_path(false);
st = settings_PIETOOLS_stripped_2D_PIE2PDE_PlateEq_Top(1);
tabs = {'LF_deg (Q, lpivar_2d)',st.LF_deg.d2; 'LF_pos_deg (R = T''Q, poslpivar_2d)',st.LF_pos_deg.d2; ...
        'diff_deg (-D, poslpivar_2d)',st.diff_deg.d2};
fix = st.LF_pos_deg.d2;     fix{3,3} = fix{2,2};
tabs(end+1,:) = {'LF_pos_deg with d2{3,3} = d2{2,2} (line 157 as presumably intended)',fix};
lab = {'oo','ao','bo';'oa','aa','ba';'ob','ab','bb'};   % d2{i,j}: i over x (o,a,b), j over y
lab = lab';     % so lab{i,j} = Z2 with i the x-index, j the y-index
vn = {{'ss1';'ss2'}, {'ss1';'tt1';'ss2'}, {'ss1';'ss2';'tt2'}, {'ss1';'tt1';'ss2';'tt2'}};
for t = 1:size(tabs,1)
    d2 = tabs{t,2};
    n = zeros(3,3);
    for i = 1:3
        for j = 1:3
            dk = d2{i,j};
            [dk,nu] = pdj_reduce_joint_degs(dk);
            if i==1 && j==1,  v = vn{1};  elseif j==1,  v = vn{2};  elseif i==1,  v = vn{3};  else,  v = vn{4};  end
            Z = pdj_build_monoms(v,dk);
            n(i,j) = size(Z,1);
            if nu>0,  fprintf('   (%s: reduce_joint_degs changed the table, %d cycle(s))\n',lab{i,j},nu);  end
        end
    end
    fprintf('%s\n',tabs{t,1});
    for i = 1:3
        fprintf('   %s %5d   %s %5d   %s %5d\n',lab{i,1},n(i,1),lab{i,2},n(i,2),lab{i,3},n(i,3));
    end
    fprintf('   sum %d monomials; Gram for 2 components %d, Gram entries (upper triangle) %d\n', ...
        sum(n(:)),2*sum(n(:)),(2*sum(n(:)))*(2*sum(n(:))+1)/2);
end
end
