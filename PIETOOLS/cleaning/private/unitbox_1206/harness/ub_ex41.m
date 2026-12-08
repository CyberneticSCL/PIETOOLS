function ub_ex41(H,BL)
% UB_EX41(H,BL) example 41 (PIETOOLS_PDE_Ex_Heat_Eq_w_Delayed_Boundary_Input;
% PIE on [0,1]x[1,2], mapped under the gate |s_k| > 1) on the tree H:
% PIETOOLS_stability in form 'Q' with the settings the example ships, then
% st.eppos 1e-2, st.epneg 1e-3 and SeDuMi, and POST_VERIFY of the shipped
% run on the PIE of its program (info.unitbox.PIE when mapped). One line
% '## ...' per run. MMP, 12/06/2026 (scratch test of the unit-box gate).
ds_setup(H);    addpath(BL);
evalin('base','clear');     evalin('base','silent_initialize_pde = true;');
[PDE_t,st0] = PIETOOLS_PDE_Ex_Heat_Eq_w_Delayed_Boundary_Input(0,{});
PDE = initialize_PIETOOLS_PDE(PDE_t,true);
PIE = convert_PIETOOLS_PDE(PDE);
fprintf('## PIE dom %s\n',mat2str(PIE.dom));
st1 = st0;  st1.eppos = 1e-2;
st2 = st0;  st2.epneg = 1e-3;
st3 = st0;  st3.sos_opts.solver = 'sedumi';
V = {'shipped',st0; 'eppos 1e-2',st1; 'epneg 1e-3',st2; 'sedumi',st3};
for i = 1:size(V,1)
    t0 = tic;
    try
        [prog,~,info] = PIETOOLS_stability(PIE,V{i,2},'Q');
        mapped = isfield(info,'unitbox') && ~isempty(info.unitbox);
        fprintf('## %-11s status %-11s certified %d dw %d mapped %d  %.1f s\n', ...
                V{i,1},info.status,info.certified,info.dw,mapped,toc(t0));
        if i==1
            PIEc = PIE;     if mapped,  PIEc = info.unitbox.PIE;    end
            try
                [ok,r2] = post_verify(PIEc,V{1,2},'Q',prog,info);
                fprintf('## post_verify of the shipped run: ok %d, r2 %s\n',ok,mat2str(r2,3));
            catch ME
                fprintf('## post_verify of the shipped run: error %s\n',ME.message);
            end
        end
    catch ME
        fprintf('## %-11s error %s  %.1f s\n',V{i,1},ME.message,toc(t0));
    end
end
fprintf('## ub_ex41 done %s, peak %.2f GB\n',char(datetime('now')),ds_peak());
end
