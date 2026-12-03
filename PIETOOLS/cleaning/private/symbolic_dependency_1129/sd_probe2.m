function sd_probe2(P)
% SD_PROBE2(P) – symbolic calls with character variable names, num2cell on sym, and the polynomial
% class (tree P on the path), as a replacement design would use them.
sd_setup_path(P, false);
syms st sx sy
f = sin(pi*sx)*exp(-st);
c = num2cell([sym(0.5), sin(pi*sx)]);   fprintf('num2cell(sym row): class %s, entry 2 %s\n', class(c), char(c{2}));
c = num2cell([0.5 0 1]);                 fprintf('num2cell(double row): class %s\n', class(c));
r = subs(f, 'st', 0);                    fprintf('subs(f,''st'',0) = %s\n', char(r));
r = subs(f, {'sx','st'}, {0.5, 0});      fprintf('subs(f,{''sx'',''st''},{0.5,0}) = %s\n', char(r));
r = diff(f, 'sx', 2);                    fprintf('diff(f,''sx'',2) = %s, equal to diff(f,sx,2): %d\n', char(r), isequal(r, diff(f,sx,2)));
h = matlabFunction(exp(-st), 'Vars', 'st'); fprintf('matlabFunction(...,''Vars'',''st''): %s\n', func2str(h));
try, r = has(f, 'sx'); fprintf('has(f,''sx'') = %d\n', r); catch e, fprintf('has(f,''sx'') ERROR %s\n', e.message); end
% polynomial class
pvar s1 t
p = 0.5 - 2*s1^2 + s1^3;
fprintf('class %s, isa polynomial %d, varname %s, coefficient %s, degmat %s\n', class(p), isa(p,'polynomial'), ...
    p.varname{1}, mat2str(full(p.coefficient')), mat2str(full(p.degmat')));
g = [0.1; 0.2];
fprintf('double(subs(p,s1,g)) = %s\n', mat2str(double(subs(p, s1, g))',15));
fprintf('size of double(subs(p,{''s1''},g)) = %s\n', mat2str(size(double(subs(p, {'s1'}, g)))));
d = diff(p, s1);  fprintf('diff(p,s1) at 0.1: %.15g (exact %.15g)\n', double(subs(d,s1,0.1)), 3*0.01-4*0.1);
d0 = diff(diff(diff(diff(p, s1), s1), s1), s1); fprintf('4th derivative: class %s, isdouble %d, nvars %d, value %g\n', ...
    class(d0), isdouble(d0), d0.nvars, double(d0));
q = polynomial(3);  fprintf('polynomial(3): nvars %d, isdouble %d\n', q.nvars, isdouble(q));
pt = 2*t^2 - t;  fprintf('time polynomial varname %s\n', pt.varname{1});
z = 0*s1;  fprintf('0*s1: class %s, nvars %d, isdouble %d\n', class(z), z.nvars, isdouble(z));
end
