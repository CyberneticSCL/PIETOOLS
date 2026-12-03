function lf_compare(fa, fb)
% LF_COMPARE(FA,FB) compares two LF_MEASURE records: the H2 witness values and the PIESIM
% solution histories (largest absolute difference over every numeric leaf)
A = load(fa);  A = A.R;  B = load(fb);  B = B.R;
fprintf('%s (hide %d) against %s (hide %d)\n', fa, A.hide, fb, B.hide);
for i = 1:numel(A.h2)
    a = A.h2(i);  b = B.h2(i);
    fprintf('h2  %-10s ok %d/%d  h2 %.15g / %.15g  rel diff %.2e\n', a.name, a.ok, b.ok, a.h2, b.h2, ...
        abs(a.h2-b.h2)/abs(a.h2));
end
for i = 1:numel(A.sim)
    a = A.sim(i);  b = B.sim(i);
    if a.ok && b.ok,  d = maxdiff(a.sol, b.sol);  else,  d = NaN;  end
    fprintf('sim %-11s ok %d/%d  max|diff| %.3g  %s %s\n', a.name, a.ok, b.ok, d, a.msg, b.msg);
end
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
    d = double(~isequal(a,b))*Inf;  if isnan(d),  d = 0;  end
end
end
