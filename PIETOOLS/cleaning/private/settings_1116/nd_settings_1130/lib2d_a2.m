function lib2d_a2(label)
% LIB2D_A2(LABEL) the 2-D library examples with their shipped st and with
% the multiplier theta-length of the 2-D storage entry raised to 2 (the
% transport finding of 11/30): each flagged executive (stability,
% Hinf_gain, with the forms the file names) run both ways; one CSV row per
% run: file, executive, form, variant, status, certified, value, nx, m,
% seconds. Runs on Sol (nd1130 tree) or the workstation.
here = fileparts(mfilename('fullpath'));
diary(fullfile(here,[label '_diary.log']));
root = 'C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS';
if ~ispc,   root = '/scratch/mpeet/pietools/nd1130/PIETOOLS';   end
if isempty(which('poslpivar')),  run(fullfile(root,'pietools_path_update.m'));  end
warning('off','sopvar:noncanonicalMultiplier');
warning('off','sdopvar:noncanonicalMultiplier');
fprintf('--- %s (%s)\n',label,datestr(now,'yyyy-mm-dd HH:MM:SS'));
d = [dir(fullfile(root,'PIETOOLS_examples','Examples_Library','2D','*.m')); ...
     dir(fullfile(root,'PIETOOLS_examples','Examples_Library','2D','Hinf_Gain_Examples','*.m'))];
out = fullfile(here,[label '.csv']);
if ~exist(out,'file')
    fid = fopen(out,'w');   fprintf(fid,'file,exec,form,variant,status,certified,value,nx,m,seconds,note\n');    fclose(fid);
end
flags = {'stability','Hinf_gain'};
for i = 1:numel(d)
    nm = d(i).name(1:end-2);
    evalin('base','clear');
    for f = flags,  evalin('base',[f{1} ' = 0;']);  end
    evalin('base','stability_form = '''';');   evalin('base','Hinf_gain_form = '''';');
    try
        fh = str2func(nm);
        [PDE,st] = fh(0,{});
        PIE = convert_PIETOOLS_PDE(PDE);
    catch ME
        fid = fopen(out,'a');   fprintf(fid,'%s,,,,ERR,0,,,,,%s\n',nm,strrep(ME.message,',',';'));  fclose(fid);
        continue
    end
    st.sop.verbose = false;
    if isfield(st,'settings_2d'),   fid = fopen(out,'a');   fprintf(fid,'%s,,,,SKIP,0,,,,,explicit settings_2d\n',nm);  fclose(fid);    continue,   end
    for f = flags
        if ~isequal(evalin('base',f{1}),1),    continue,   end
        form = evalin('base',[f{1} '_form']);  if isempty(form),  form = 'P';  end
        for variant = {'shipped','a2'}
            s2 = st;
            if strcmp(variant{1},'a2'),  s2.lpi.pos.len_sos{2}(1,:) = [2 2];  end
            t0 = tic;   val = NaN;  nx = NaN;  m = NaN;  status = 'ERR';  cert = 0;  note = '';
            try
                switch f{1}
                    case 'stability',   [~,~,info] = PIETOOLS_stability(PIE,s2,form);
                    case 'Hinf_gain',   [~,~,val,info] = PIETOOLS_Hinf_gain(PIE,s2,form);
                end
                status = info.status;   cert = info.certified;
                if isfield(info,'shape') && isstruct(info.shape)
                    if isfield(info.shape,'nx'),    nx = info.shape.nx;     end
                    if isfield(info.shape,'m'),     m = info.shape.m;       end
                end
            catch ME
                note = strrep(ME.message,',',';');
            end
            fid = fopen(out,'a');
            fprintf(fid,'%s,%s,%s,%s,%s,%d,%.8g,%d,%d,%.1f,%s\n',nm,f{1},form,variant{1},status,cert,val,nx,m,toc(t0),note);
            fclose(fid);
            fprintf('ROW %s %s %s %s: %s %d %.8g nx %d m %d %.1f s %s\n',nm,f{1},form,variant{1},status,cert,val,nx,m,toc(t0),note);
        end
    end
end
fprintf('--- done (%s)\n',datestr(now,'yyyy-mm-dd HH:MM:SS'));
diary off
end
