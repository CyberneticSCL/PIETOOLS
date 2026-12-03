function sd_run_lib(P, hide_sym, in, out)
% SD_RUN_LIB(P,HIDE_SYM,IN,OUT) runs PIESIM of tree P on every converted library example in IN
% (written by sd_convert) with the options of fixture F1 (p0_f1.m): N 16 (1D) or 8 (2D), tf 0.1,
% dt 1e-3, BDF order 2, no plots; ifexact false (no exact solution after conversion).
% Writes OUT/<label>.mat (solution, grid, status, msg, seconds) and one line per example in
% OUT/run_lib.tsv, appended as each finishes.
sd_setup_path(P, hide_sym);
set(groot,'DefaultFigureVisible','off');
if ~exist(out,'dir'), mkdir(out); end
tsv = fullfile(out,'run_lib.tsv');
fid = fopen(tsv,'w'); fprintf(fid,'label\tsymbolic\tstatus\tseconds\tframe\tmessage\n'); fclose(fid);
files = dir(fullfile(in,'*D_ex*.mat'));
for k = 1:numel(files)
    [~,label] = fileparts(files(k).name);
    fprintf('\n@@@ %s %s\n', label, char(datetime('now')));
    S = load(fullfile(in,files(k).name));
    opts = struct('N',16,'tf',0.1,'intScheme',1,'Norder',2,'dt',1e-3,'plot','no','ploteig','no','ifexact',false);
    if startsWith(label,'2D'), opts.N = 8; end
    status = 'PASS'; frame = ''; msg = ''; solution = []; grid = []; t = tic;
    try
        clear stateNameGenerator
        [solution, grid] = PIESIM(S.PDE, opts, S.uinput);
    catch err
        status = 'FAIL'; msg = regexprep(err.message,'\s+',' ');
        st = err.stack; i = find(contains(lower({st.file}),'pietools'),1);
        if ~isempty(i), [~,fn] = fileparts(st(i).file); frame = sprintf('%s:%d',fn,st(i).line); end
    end
    seconds = toc(t);
    save(fullfile(out,[label '.mat']),'solution','grid','status','msg','seconds','-v7');
    fid = fopen(tsv,'a'); fprintf(fid,'%s\t%d\t%s\t%.2f\t%s\t%s\n',label,~hide_sym,status,seconds,frame,msg); fclose(fid);
    fprintf('@@@ %s: %s %.2f s %s %s\n', label, status, seconds, frame, msg);
    close all force
end
end
