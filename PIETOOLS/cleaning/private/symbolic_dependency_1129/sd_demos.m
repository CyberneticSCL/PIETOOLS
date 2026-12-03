function sd_demos(P, out, tag, demos)
% SD_DEMOS(P,OUT,TAG,DEMOS) runs the DEMOs that call PIESIM (sym inputs) from tree P in the base
% workspace, with figures off, and saves every base variable whose name starts with 'solution'
% to OUT/demo_<name>_<TAG>.mat. One line per DEMO in OUT/demos.tsv.
if nargin<4 || isempty(demos)
    demos = {'DEMO1_stability_and_simulation','DEMO5_Hinf_optimal_estimator', ...
        'DEMO6_Hinf_optimal_control','DEMO7_observer_based_control','DEMO9_L2_gain_analysis', ...
        'DEMO13_Hinf_OFcontrol'};
end
sd_setup_path(P, false);
set(groot,'DefaultFigureVisible','off');
if ~exist(out,'dir'), mkdir(out); end
tsv = fullfile(out,'demos.tsv');
if ~exist(tsv,'file'), fid = fopen(tsv,'w'); fprintf(fid,'tree\tdemo\tstatus\tseconds\tsaved\tmessage\n'); fclose(fid); end
for k = 1:numel(demos)
    f = fullfile(P,'PIETOOLS_demos',[demos{k} '.m']);
    fprintf('\n===== BEGIN %s (%s)\n', demos{k}, tag);
    status = 'PASS'; msg = ''; t = tic;
    try
        evalin('base', sprintf('run(''%s'');', f));
    catch err
        status = 'FAIL'; msg = regexprep(err.message,'\s+',' ');
    end
    sec = toc(t);
    echo off all;  close all force;
    names = evalin('base','who');  names = names(startsWith(names,'solution'));
    S = struct();
    for j = 1:numel(names), S.(names{j}) = evalin('base', names{j}); end
    save(fullfile(out,sprintf('demo_%s_%s.mat',demos{k},tag)),'-struct','S','-v7');
    evalin('base','clear');
    fid = fopen(tsv,'a'); fprintf(fid,'%s\t%s\t%s\t%.1f\t%s\t%s\n',tag,demos{k},status,sec,strjoin(names,' '),msg); fclose(fid);
    fprintf('===== END %s: %s %.1f s, saved %s %s\n', demos{k}, status, sec, strjoin(names,' '), msg);
end
end
