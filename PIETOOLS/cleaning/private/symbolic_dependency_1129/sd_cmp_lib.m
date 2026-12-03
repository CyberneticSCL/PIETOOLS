function sd_cmp_lib(f1_head, f1_proto, symfree, int2dir, out)
% SD_CMP_LIB(F1_HEAD,F1_PROTO,SYMFREE,INT2DIR,OUT) compares
% (a) fixture F1 (p0_f1.m: PIESIM on the 73 library examples, sym inputs) on HEAD and on the
%     prototype: isequaln of the solution and of the captured discretization (cap.Dop, cap.coeff);
% (b) the converted examples run without the Symbolic Math Toolbox (sd_run_lib) against F1 on
%     HEAD: largest |a-b| / largest |b| over solution.final.primary and solution.timedep.primary;
% (c) intScheme 2 (sd_int2): prototype (integral) against HEAD (int), and the times.
% Needs the Symbolic Math Toolbox (the F1 records hold sym inputs).
fid = fopen(fullfile(out,'cmp_f1.tsv'),'w');
fprintf(fid,'label\thead_status\tproto_status\tsolution_identical\tDop_identical\tcoeff_identical\trel_diff\n');
L = dir(fullfile(f1_head,'*D_ex*.mat'));
n_ok = 0; n_id = 0;
for k = 1:numel(L)
    A = load(fullfile(f1_head,L(k).name));  B = load(fullfile(f1_proto,L(k).name));
    si = isequaln(A.solution,B.solution);
    di = isstruct(A.cap) && isstruct(B.cap) && isequaln(A.cap.Dop,B.cap.Dop);
    ci = isstruct(A.cap) && isstruct(B.cap) && isequaln(A.cap.coeff,B.cap.coeff);
    rd = NaN;
    if strcmp(A.rec.status,'ok') && strcmp(B.rec.status,'ok'), rd = reldiff(B.solution, A.solution); n_ok = n_ok+1; n_id = n_id + (si && di && ci); end
    fprintf(fid,'%s\t%s\t%s\t%d\t%d\t%d\t%.3g\n', A.label, A.rec.status, B.rec.status, si, di, ci, rd);
end
fclose(fid);
fprintf('(a) F1: %d examples, %d ok on both trees, %d identical in solution, Dop and coeff\n', numel(L), n_ok, n_id);
fid = fopen(fullfile(out,'cmp_symfree.tsv'),'w');
fprintf(fid,'label\tsymfree_status\thead_status\tfinal_rel\ttimedep_rel\tmessage\n');
L = dir(fullfile(symfree,'*D_ex*.mat'));
for k = 1:numel(L)
    S = load(fullfile(symfree,L(k).name));  A = load(fullfile(f1_head,L(k).name));
    r = [NaN NaN];
    if strcmp(S.status,'PASS') && strcmp(A.rec.status,'ok')
        [fs, ts] = flat(S.solution);  [fa, ta] = flat(A.solution);
        r = [max(abs(fs-fa))/max(abs(fa)), max(abs(ts-ta))/max(abs(ta))];
    end
    fprintf(fid,'%s\t%s\t%s\t%.3g\t%.3g\t%s\n', L(k).name(1:end-4), S.status, A.rec.status, r, S.msg);
end
fclose(fid);
if nargin>3 && ~isempty(int2dir)
    fid = fopen(fullfile(out,'cmp_int2.tsv'),'w');
    fprintf(fid,'example\thead_seconds\tproto_seconds\tfinal_rel\n');
    L = dir(fullfile(int2dir,'int2_head_ex*.mat'));
    for k = 1:numel(L)
        A = load(fullfile(int2dir,L(k).name));
        B = load(fullfile(int2dir,strrep(L(k).name,'head','proto')));
        r = NaN;
        if strcmp(A.status,'PASS') && strcmp(B.status,'PASS')
            fa = cell2mat(cellfun(@(c) c(:), A.solution.final.primary(:), 'UniformOutput', false));
            fb = cell2mat(cellfun(@(c) c(:), B.solution.final.primary(:), 'UniformOutput', false));
            r = max(abs(fb-fa))/max(abs(fa));
        end
        fprintf(fid,'%s\t%.2f\t%.2f\t%.3g\n', L(k).name(11:14), A.seconds, B.seconds, r);
    end
    fclose(fid);
end
end

function r = reldiff(a, b)
[fa, ta] = flat(a);  [fb, tb] = flat(b);
r = max([max(abs(fa-fb))/max(abs(fb)), max(abs(ta-tb))/max(abs(tb))]);
end

function [f, t] = flat(s)
f = cell2mat(cellfun(@(c) double(c(:)), s.final.primary(:), 'UniformOutput', false));
t = [];
if isfield(s,'timedep') && isfield(s.timedep,'primary')
    t = cell2mat(cellfun(@(c) double(c(:)), s.timedep.primary(:), 'UniformOutput', false));
end
if isempty(t), t = f; end
end
