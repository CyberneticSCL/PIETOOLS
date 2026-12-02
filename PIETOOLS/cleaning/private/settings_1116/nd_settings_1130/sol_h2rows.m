% SOL_H2ROWS: the four 2-D gain rows of the library (PDE 45, 46, 47, 71) at
% light through the H2 norm ('o', 'c') and the gain ('Q', 'Qd') executives,
% before (side copies of 12/01 02:00) and after the direct construction;
% writes h2rows.csv (12/01/2026).
addpath('/scratch/mpeet/pietools/solvers/mosek/11.0/toolbox/r2019b');
addpath('/scratch/mpeet/pietools/solvers/SeDuMi_1_3');
run('/scratch/mpeet/pietools/nd1130/PIETOOLS/pietools_path_update.m');
addpath('/scratch/mpeet/pietools/nd1130/jobs');
cd('/scratch/mpeet/pietools/nd1130/jobs');
diary('h2rows_diary.log');
files = {'PIETOOLS_PDE_Ex_2D_ReactionDiffusion_DDDN','PIETOOLS_PDE_Ex_2D_ReactionDiffusion_DDDD', ...
         'PIETOOLS_PDE_Ex_2D_ReactionDiffusion_DNDN','PIETOOLS_PDE_Ex_2D_Heat_Eq_Exact_Gain_Lidstrom'};
ids = [45 46 47 71];
fid = fopen('h2rows.csv','a');
fprintf(fid,'id,executive,form,version,status,certified,value,nx,m,seconds\n');
warning('off','all');
for k = 1:numel(files)
    clear stateNameGenerator
    PDE = feval(files{k},0,{});
    PIE = convert_PIETOOLS_PDE(PDE);
    st = lpisettings('light');   st.sop.verbose = false;
    runs = {'H2_norm','o','old',@() PIETOOLS_H2_norm_old(PIE,st,'o'); 'H2_norm','o','new',@() PIETOOLS_H2_norm(PIE,st,'o'); ...
            'H2_norm','c','old',@() PIETOOLS_H2_norm_old(PIE,st,'c'); 'H2_norm','c','new',@() PIETOOLS_H2_norm(PIE,st,'c'); ...
            'Hinf_gain','Q','new',@() PIETOOLS_Hinf_gain(PIE,st,'Q'); 'Hinf_gain','Qd','old',@() PIETOOLS_Hinf_gain_qdold(PIE,st,'Qd'); ...
            'Hinf_gain','Qd','new',@() PIETOOLS_Hinf_gain(PIE,st,'Qd')};
    for r = 1:size(runs,1)
        t0 = tic;   val = NaN;  status = 'ERR';  cert = 0;  nx = NaN;  m = NaN;
        try
            if strcmp(runs{r,1},'H2_norm'),  [~,~,val,~,~,info] = runs{r,4}();
            else,                            [~,~,val,info] = runs{r,4}();   end
            status = info.status;   cert = info.certified;
            if isfield(info,'shape') && isstruct(info.shape)
                if isfield(info.shape,'nx'),  nx = info.shape.nx;  end
                if isfield(info.shape,'m'),   m = info.shape.m;    end
            end
        catch ME
            status = ['ERR ' strrep(ME.message,',',';')];
        end
        row = sprintf('%d,%s,%s,%s,%s,%d,%.8g,%d,%d,%.1f\n',ids(k),runs{r,1},runs{r,2},runs{r,3},status,cert,val,nx,m,toc(t0));
        fprintf(fid,'%s',row);  fprintf('ROW %s',row);
    end
end
fclose(fid);
diary off
