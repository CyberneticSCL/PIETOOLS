function h2check(out)
% H2CHECK(OUT) the H2-norm executive after the trace-space error (12/01):
% the 1-D heat with w in L2 in each form (expected: 'c' 0.2041; 'o', 'oco'
% the error; 'cco' as before) and the two library examples with an H2
% test, through their files and st; rows to OUT.
s1 = polynomial({'s1'});     % (pvar assigns into the caller, which a nested function makes static)
warning('off','all');
fid = fopen(out,'a');   fprintf(fid,'case,form,status,certified,value,seconds,note\n');
clear stateNameGenerator
x = pde_var(1,s1,[0,1]);   z = pde_var('out',1);   w = pde_var('in',1,s1,[0,1]);
PIE = convert_PIETOOLS_PDE([diff(x,'t')==diff(x,s1,2) + w;  z==int(x,s1,[0,1]);  subs(x,s1,0)==0;  subs(x,s1,1)==0]);
st = lpisettings('light');  st.sop.verbose = false;
for f = {'c','o','cco','oco'},  one(PIE,st,'1D_L2',f{1});  end
for ex = {'PIETOOLS_PDE_Ex_Transport_Eq_with_Disturbance2','PIETOOLS_PDDE_Ex'}
    clear stateNameGenerator
    [PDE,st] = feval(ex{1},0,{});    st.sop.verbose = false;
    PIE = convert_PIETOOLS_PDE(PDE);
    for f = {'oco','cco'},  one(PIE,st,ex{1},f{1});  end
end
fclose(fid);
    function one(PIE,st,nm,form)
        t0 = tic;   val = NaN;  status = 'ERR';  cert = 0;  note = '';
        try
            [~,~,val,~,~,info] = PIETOOLS_H2_norm(PIE,st,form);
            status = info.status;   cert = info.certified;
        catch ME
            note = strrep(ME.identifier,',',';');
        end
        row = sprintf('%s,%s,%s,%d,%.8g,%.1f,%s\n',nm,form,status,cert,val,toc(t0),note);
        fprintf(fid,'%s',row);  fprintf('ROW %s',row);
    end
end
