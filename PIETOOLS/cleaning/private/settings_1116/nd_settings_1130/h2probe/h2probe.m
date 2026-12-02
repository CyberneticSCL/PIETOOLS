function h2probe(out)
% H2PROBE(OUT) the H2-norm executive on 2-D heat plants that differ in one
% feature each, to locate the 2-D failure (12/01/2026): w distributed in
% L2 vs w(t) uniform vs w(t) weighted; forms 'c', 'o', 'oco', 'cco';
% rows to OUT (csv). 1-D twin first as the control.
pvar s1 s2
warning('off','all');
fid = fopen(out,'a');   fprintf(fid,'case,form,status,certified,value,nx,m,seconds\n');
cases = {'1D_L2','1D_uni','2D_L2','2D_uni','2D_wt'};
for c = 1:numel(cases)
    clear stateNameGenerator
    if startsWith(cases{c},'1D'),   s = s1;  dom = [0,1];  else,   s = [s1;s2];  dom = [0,1;0,1];  end
    x = pde_var(1,s,dom);   z = pde_var('out',1);
    lap = diff(x,s1,2);     if numel(s)==2,  lap = lap + diff(x,s2,2);  end
    switch cases{c}(4:end)
        case 'L2',   w = pde_var('in',1,s,dom);   rhs = lap + w;
        case 'uni',  w = pde_var('in',1);         rhs = lap + w;
        case 'wt',   w = pde_var('in',1);         wt = s1*(1-s1)*s2*(1-s2);   rhs = lap + wt*w;
    end
    PDE = [diff(x,'t')==rhs;  z==int(x,s,dom);  subs(x,s1,0)==0;  subs(x,s1,1)==0];
    if numel(s)==2,  PDE = [PDE; subs(x,s2,0)==0;  subs(x,s2,1)==0];  end
    PIE = convert_PIETOOLS_PDE(PDE);
    st = lpisettings('light');  st.sop.verbose = false;
    for f = {'c','o','cco','oco'}
        t0 = tic;   val = NaN;  status = 'ERR';  cert = 0;  nx = NaN;  m = NaN;
        try
            [~,~,val,~,~,info] = PIETOOLS_H2_norm(PIE,st,f{1});
            status = info.status;   cert = info.certified;
            if isfield(info,'shape') && isstruct(info.shape)
                if isfield(info.shape,'nx'),  nx = info.shape.nx;  end
                if isfield(info.shape,'m'),   m = info.shape.m;    end
            end
        catch ME
            status = ['ERR ' strrep(ME.message,',',';')];
        end
        row = sprintf('%s,%s,%s,%d,%.8g,%d,%d,%.1f\n',cases{c},f{1},status,cert,val,nx,m,toc(t0));
        fprintf(fid,'%s',row);  fprintf('ROW %s',row);
    end
end
fclose(fid);
end
