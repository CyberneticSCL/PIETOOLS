function sd_int2(P, out, tag, examples)
% SD_INT2(P,OUT,TAG,EXAMPLES) runs PIESIM of tree P with opts.intScheme = 2 (integration through
% the eigendecomposition of Atotal) on 1D library examples EXAMPLES with their sym inputs:
% N 8, tf 0.1, no plots. HEAD integrates the convolution integrals with int (Symbolic Math
% Toolbox), the prototype with integral (core MATLAB). Writes OUT/int2_<TAG>_exNN.mat and one
% line per example to OUT/int2.tsv.
sd_setup_path(P, false);
set(groot,'DefaultFigureVisible','off');
if ~exist(out,'dir'), mkdir(out); end
tsv = fullfile(out,'int2.tsv');
if ~exist(tsv,'file'), fid = fopen(tsv,'w'); fprintf(fid,'tree\texample\tstatus\tseconds\tmessage\n'); fclose(fid); end
for ex = examples
    clear stateNameGenerator
    [PDE,uinput] = examples_pde_library_PIESIM_1D(ex);
    opts = struct('N',8,'tf',0.1,'intScheme',2,'Norder',2,'dt',1e-3,'plot','no','ploteig','no','ifexact',false);
    status = 'PASS'; msg = ''; solution = []; t = tic;
    try
        solution = PIESIM(PDE, opts, uinput);
    catch err
        status = 'FAIL'; msg = regexprep(err.message,'\s+',' ');
    end
    seconds = toc(t);
    save(fullfile(out,sprintf('int2_%s_ex%02d.mat',tag,ex)),'solution','status','msg','seconds','-v7');
    fid = fopen(tsv,'a'); fprintf(fid,'%s\t%d\t%s\t%.2f\t%s\n',tag,ex,status,seconds,msg); fclose(fid);
    fprintf('int2 %s ex %d: %s %.2f s %s\n', tag, ex, status, seconds, msg);
end
end
