function av_one(tag)
% AV_ONE(TAG): one variant of the autonomous run of 12/03/2026 (row TAG of
% av.csv, '|'-separated: tag|id|file|index|mods|flags|stop|tree) through the
% library path: the example file, its st with MODS evaluated (statements on
% st), FLAGS evaluated in the base workspace after the example call
% (overrides of tests and forms), convert, PIETOOLS_auto_execute; each test
% with the eta gate (status optimal, eta <= 1e-7), appended to
% av_results.csv. STOP 1: the shadow Sedumi2Mosek reports the SDP size and
% stops. TREE: the folder of the PIETOOLS copy under the run folder
% ('ndopvar' = export of HEAD c4557f5e code with the pending example 77
% change) or an absolute path. MMP, 12/03/2026.
here = fileparts(mfilename('fullpath'));
o = detectImportOptions(fullfile(here,'av.csv'),'Delimiter','|');     % ids such as X3: the text columns as text
o = setvartype(o,{'tag','id','file','mods','flags','tree'},'char');
T = readtable(fullfile(here,'av.csv'),o);
r = T(strcmp(T.tag,tag),:);
if height(r)~=1,  error('av_one:tag','tag %s: %d rows',tag,height(r));  end
tree = char(r.tree);  if isempty(tree),  tree = 'ndopvar';  end
if ispc && ~contains(tree,':'),  H = fullfile(fileparts(here),'platedj',tree,'PIETOOLS');
elseif ~ispc,  H = fullfile('/scratch/mpeet/pietools/auto1203',tree,'PIETOOLS');
else,  H = tree;  end
diary(fullfile(here,'logs',[tag '.log']));
p = strsplit(path,pathsep);
p = p(startsWith(lower(p),lower('C:\Users\mpeet\OneDrive\Documents\GitHub\PIETOOLS')));
if ~isempty(p),  rmpath(p{:});  end
run(fullfile(H,'pietools_path_update.m'));
addpath(here);
if r.stop==1,  addpath(fullfile(here,'shadow'));  end
fn = char(r.file);
fprintf('### av_one %s (%s): id %s, %s\n### tree %s\n### mods: %s\n### flags: %s\n### file %s\n', ...
    tag,char(datetime('now')),char(string(r.id)),fn,H,char(r.mods),char(r.flags),which(fn));
flags = {'stability','stability_dual','Hinf_gain','Hinf_gain_dual','Hinf_estimator', ...
         'Hinf_control','H2_norm','H2_norm_dual','H2_estimator','H2_control'};
outs = struct('stability','info_stability','stability_dual','info_stability_d','Hinf_gain','info_Hinf_gain', ...
    'Hinf_gain_dual','info_Hinf_gain_d','Hinf_control','info_control','Hinf_estimator','info_estimator', ...
    'H2_norm','info_H2_norm','H2_norm_dual','info_H2_norm_d','H2_control','info_control','H2_estimator','info_estimator');
vals = struct('Hinf_gain','Hinf_gain','Hinf_gain_dual','Hinf_gain_dual','Hinf_control','Hinf_gain_control', ...
    'Hinf_estimator','Hinf_gain_estimator','H2_norm','H2_norm','H2_norm_dual','H2_norm_dual', ...
    'H2_control','H2_norm_control','H2_estimator','H2_norm_estimator');
evalin('base','clear');     evalin('base','silent_initialize_pde = true;');
for f = flags,  evalin('base',[f{1},' = 0;']);  end
evalin('base','stability_form = '''';');  evalin('base','Hinf_gain_form = '''';');  evalin('base','H2_norm_form = '''';');
t0 = tic;   rf = fullfile(here,'av_results.csv');
if ~exist(rf,'file'),  fid = fopen(rf,'w');  fprintf(fid,'tag,id,test,form,status,eta,gate,value,ndv,m,seconds,note\n');  fclose(fid);  end
try
    nout = nargout(fn);  args = {0,{}};
    ix = r.index;  if iscell(ix),  ix = str2double(ix{1});  end
    if isfinite(ix),  args = [{ix},args];  end
    o = cell(1,max(nout,1));  [o{:}] = feval(fn,args{:});
    PDE_t = o{1};  st = o{end};
    if ~isempty(char(r.mods)),  eval(char(r.mods));  end
    PDE = initialize_PIETOOLS_PDE(PDE_t,true);
    PIE = convert_PIETOOLS_PDE(PDE);
    assignin('base','PIE',PIE);  assignin('base','settings',st);
    if ~isempty(char(r.flags)),  evalin('base',char(r.flags));  end
    on = flags(cellfun(@(f) isequal(evalin('base',f),1), flags));
    evalin('base','PIETOOLS_auto_execute');
    for f = on
        [status,eta,val,ndv,m] = readout(f{1},outs,vals);
        frm = '';  if contains(f{1},'stab'),  frm = evalin('base','stability_form');
        elseif contains(f{1},'Hinf'),  frm = evalin('base','Hinf_gain_form');  elseif contains(f{1},'H2'),  frm = evalin('base','H2_norm_form');  end
        line(rf,tag,r.id,f{1},frm,status,eta,val,ndv,m,toc(t0),'');
    end
catch ME
    msg = strrep(ME.message,newline,' ');
    st0 = 'error';  if strcmp(ME.identifier,'pdj:stop'),  st0 = 'stopped';  end
    line(rf,tag,r.id,'','',st0,NaN,NaN,NaN,NaN,toc(t0),msg);
end
diary off
end

function [status,eta,val,ndv,m] = readout(f,outs,vals)
status = '';  eta = NaN;  val = NaN;  ndv = NaN;  m = NaN;
if isfield(outs,f) && evalin('base',sprintf('exist(''%s'',''var'')',outs.(f)))
    info = evalin('base',outs.(f));
    if isstruct(info) && isfield(info,'status'),  status = info.status;  end
    h = [];
    if isstruct(info) && isfield(info,'hist') && ~isempty(info.hist),  h = info.hist(end);
    elseif isstruct(info) && isfield(info,'aux') && isfield(info.aux,'hist') && ~isempty(info.aux.hist),  h = info.aux.hist(end);  end
    if ~isempty(h),  eta = h.eta;  ndv = h.ndv;  m = h.m;  end
end
if isfield(vals,f) && evalin('base',sprintf('exist(''%s'',''var'')',vals.(f)))
    v = evalin('base',vals.(f));  if isnumeric(v) && isscalar(v),  val = double(v);  end
end
end

function line(rf,tag,id,test,frm,status,eta,val,ndv,m,sec,note)
gate = 'refused';   if strcmp(status,'optimal') && eta<=1e-7,  gate = 'CERTIFIED';  end
if iscell(id),  id = id{1};  end;   id = char(string(id));
fid = fopen(rf,'a');
fprintf(fid,'%s,%s,%s,%s,%s,%.2e,%s,%.8g,%.0f,%.0f,%.1f,"%s"\n',tag,id,test,frm,status,eta,gate,val,ndv,m,sec,strrep(note,'"',''''));
fclose(fid);
fprintf('##### %s (%s) %s %s: %s, eta %.2e -> %s; value %.8g; %g variables, %g rows; %.1f s %s\n',tag,id,test,frm,status,eta,gate,val,ndv,m,sec,note);
end
