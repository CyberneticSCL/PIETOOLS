function ex2_compare(fa, fb)
% EX2_COMPARE(FA,FB) largest absolute difference between the PIESIM solutions saved in FA and FB,
% over every numeric leaf, and whether they are identical (isequaln)
A = load(fa);  B = load(fb);
fprintf('%s vs %s: max|diff| solution %.3g, grid %.3g, isequaln(solution) %d\n', fa, fb, ...
    maxdiff(A.solution, B.solution), maxdiff(A.grid, B.grid), isequaln(A.solution, B.solution));
end

function d = maxdiff(a, b)
% Largest absolute difference over the numeric leaves of A and B; Inf on a structural mismatch
if isstruct(a) && isstruct(b)
    fa = fieldnames(a);  fb = fieldnames(b);
    if ~isequal(sort(fa), sort(fb)) || numel(a)~=numel(b),  d = Inf;  return,  end
    d = 0;
    for k = 1:numel(a)
        for j = 1:numel(fa),  d = max(d, maxdiff(a(k).(fa{j}), b(k).(fa{j})));  end
    end
elseif iscell(a) && iscell(b)
    if ~isequal(size(a),size(b)),  d = Inf;  return,  end
    d = 0;
    for k = 1:numel(a),  d = max(d, maxdiff(a{k}, b{k}));  end
elseif isnumeric(a) && isnumeric(b)
    if ~isequal(size(a),size(b)),  d = Inf;  elseif isempty(a),  d = 0;
    else,  d = max(abs(double(a(:)) - double(b(:))));  end
else
    d = double(~isequaln(a,b))*Inf;  if isnan(d),  d = 0;  end
end
end
