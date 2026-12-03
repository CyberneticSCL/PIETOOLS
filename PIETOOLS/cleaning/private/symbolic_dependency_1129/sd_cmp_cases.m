function sd_cmp_cases(out)
% SD_CMP_CASES(OUT) compares the solutions saved by sd_cases in OUT. Metric: largest |a-b| over
% every entry of solution.final.primary and solution.timedep.primary (all states, all time
% steps), divided by the largest |b|; 'identical' when isequaln holds for both fields.
pairs = {
 % a (file stem)                 b (reference)              what is compared
 'd1_double_proto_sym1',        'd1_double_head_sym1',      'numeric inputs: prototype vs HEAD'
 'd1_sym_proto_sym1',           'd1_sym_head_sym1',         'sym inputs: prototype vs HEAD'
 'd1_poly_sym_proto_sym1',      'd1_poly_sym_head_sym1',    'sym polynomial inputs: prototype vs HEAD'
 'd1_samples_proto_sym1',       'd1_samples_head_sym1',     'sampled input: prototype vs HEAD'
 'd1_dist_sin_proto_sym1',      'd1_dist_sin_head_sym1',    'opts.dist sin: handles vs sym default'
 'd1_dist_sinc_proto_sym1',     'd1_dist_sinc_head_sym1',   'opts.dist sinc: handles vs sym default'
 'bc_sym_proto_sym1',           'bc_sym_head_sym1',         'boundary input, sym: prototype vs HEAD'
 'd9_sym_proto_sym1',           'd9_sym_head_sym1',         '2D, sym: prototype vs HEAD'
 'pie_sym_proto_sym1',          'pie_sym_head_sym1',        'PIE input, sym: prototype vs HEAD'
 'd1_int2_sym_proto_sym1',      'd1_int2_sym_head_sym1',    'intScheme 2: quadrature vs symbolic int'
 'd1_handle_proto_sym0',        'd1_sym_head_sym1',         'handles (no toolbox) vs sym (HEAD)'
 'd1_pair_proto_sym0',          'd1_sym_head_sym1',         '{w,dw/dt} handles (no toolbox) vs sym (HEAD)'
 'd1_handle_proto_sym0',        'd1_pair_proto_sym0',       'derivative by differences vs exact'
 'd1_poly_proto_sym0',          'd1_poly_sym_head_sym1',    'polynomial objects (no toolbox) vs sym (HEAD)'
 'd1_int2_handle_proto_sym0',   'd1_int2_sym_head_sym1',    'intScheme 2, handles+quadrature vs sym+int'
 'bc_handle_proto_sym0',        'bc_sym_head_sym1',         'boundary input, handles (no toolbox) vs sym'
 'bc_pair_proto_sym0',          'bc_sym_head_sym1',         'boundary input, {w,dw/dt} (no toolbox) vs sym'
 'd9_handle_proto_sym0',        'd9_sym_head_sym1',         '2D, handle w (no toolbox) vs sym (HEAD)'
 'pie_handle_proto_sym0',       'pie_sym_head_sym1',        'PIE input, handles (no toolbox) vs sym'
 'dde_handle_proto_sym0',       'dde_sym_head_sym1',        'DDE, handle w (no toolbox) vs sym (HEAD)'
 'dde_poly_proto_sym0',         'dde_sym_head_sym1',        'DDE, polynomial w (no toolbox) vs sym (HEAD)'
 'dde_sym_proto_sym1',          'dde_sym_head_sym1',        'DDE, sym: prototype vs HEAD'
 'd1_double_proto_sym0',        'd1_double_proto_sym1',     'toolbox off vs on, numeric'
 'd1_handle_proto_sym0',        'd1_handle_proto_sym1',     'toolbox off vs on, handles'
 'd9_handle_proto_sym0',        'd9_handle_proto_sym1',     'toolbox off vs on, 2D handle'
 'd9_handle_head_sym1',         'd9_sym_head_sym1',         'HEAD: handle w (replaced by 0) vs sym w'
 'pie_handle_head_sym1',        'pie_sym_head_sym1',        'HEAD: handle w (replaced by 0) vs sym w'
};
fid = fopen(fullfile(out,'cmp_cases.tsv'),'w');
fprintf(fid,'a\tb\tcomparison\tfinal_rel\ttimedep_rel\tidentical\n');
for k = 1:size(pairs,1)
    A = load(fullfile(out,[pairs{k,1} '.mat']));  B = load(fullfile(out,[pairs{k,2} '.mat']));
    if ~strcmp(A.status,'PASS') || ~strcmp(B.status,'PASS')
        r = {NaN, NaN, sprintf('not compared (%s, %s)', A.status, B.status)};
    else
        [fa, ta] = flat(A.solution);  [fb, tb] = flat(B.solution);
        idn = isequaln(A.solution.final.primary, B.solution.final.primary) && isequaln(ta, tb);
        r = {max(abs(fa-fb))/max(abs(fb)), max(abs(ta-tb))/max(abs(tb)), char(string(idn))};
    end
    fprintf(fid,'%s\t%s\t%s\t%.3g\t%.3g\t%s\n', pairs{k,1}, pairs{k,2}, pairs{k,3}, r{:});
    fprintf('%-28s %-24s %-46s final %.3g  timedep %.3g  identical %s\n', pairs{k,1}, pairs{k,2}, pairs{k,3}, r{:});
end
fclose(fid);
end

function [f, t] = flat(s)
f = cell2mat(cellfun(@(c) c(:), s.final.primary(:), 'UniformOutput', false));
t = [];
if isfield(s,'timedep') && isfield(s.timedep,'primary')
    t = cell2mat(cellfun(@(c) c(:), s.timedep.primary(:), 'UniformOutput', false));
end
if isempty(t), t = f; end
end
