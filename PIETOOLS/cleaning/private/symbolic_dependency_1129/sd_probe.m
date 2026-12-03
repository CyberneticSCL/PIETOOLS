% sd_probe.m – behaviour of the Symbolic Math Toolbox calls that PIESIM relies on (R2025b).
% Run with the factory path (no PIETOOLS). Each line prints one measured fact.
fprintf('MATLAB %s\n', version);
fprintf('which sinc -all:\n'); disp(which('sinc','-all'));
fprintf('exist(''syms'',''file'') = %d, exist(''sym'',''class'') = %d\n', exist('syms','file'), exist('sym','class'));
syms st sx sy
g3 = [1;2;3];
r = subs(sym(0), g3);           fprintf('subs(sym(0),[1;2;3]): size %s, class %s\n', mat2str(size(r)), class(r));
r = subs(sym(1), sx, g3);       fprintf('subs(sym(1),sx,[1;2;3]): size %s\n', mat2str(size(r)));
r = subs(sym(0.5), g3);         fprintf('subs(0.5 as sym,[1;2;3]) = %s\n', mat2str(double(r)'));
r = subs(0.5, g3);              fprintf('subs(double 0.5,[1;2;3]): size %s\n', mat2str(size(r)));
r = subs(subs(sym(2),sx,g3),sy,[4 5]); fprintf('subs(subs(sym(2),sx,col3),sy,row2): size %s\n', mat2str(size(r)));
r = subs(subs(sx*sy,sx,g3),sy,[4 5]);  fprintf('subs(subs(sx*sy,sx,col3),sy,row2) = %s\n', mat2str(double(r)));
try, r = subs({sym(1)}, g3); fprintf('subs({sym(1)},[1;2;3]): class %s size %s\n', class(r), mat2str(size(r)));
catch e, fprintf('subs({sym(1)},[1;2;3]) ERROR: %s\n', e.message); end
try, r = subs({sin(pi*sx)}, g3); fprintf('subs({sin(pi*sx)},[1;2;3]) = %s\n', mat2str(double(r)',4));
catch e, fprintf('subs({sin(pi*sx)},..) ERROR: %s\n', e.message); end
f = matlabFunction(sinc(st),'Vars',st); fprintf('matlabFunction(sinc(st)): %s\n', func2str(f));
f = matlabFunction(diff(sinc(st),st),'Vars',st); fprintf('matlabFunction(diff(sinc(st))): %s\n', func2str(f));
f = matlabFunction(1+0*st,'Vars',st); fprintf('matlabFunction(1+0*st): %s, f([0 1]) size %s\n', func2str(f), mat2str(size(f([0 1]))));
h = matlabFunction(sin(5*st)*exp(-st),'Vars',st);
d = diff(h, st);  fprintf('diff(function_handle, sym st): class %s, value %s\n', class(d), char(d));
d = diff(0.5, sx, 1); fprintf('diff(0.5,sx,1): class %s value %s\n', class(d), char(d));
d = diff(0.5, sx, 0); fprintf('diff(0.5,sx,0): class %s value %s\n', class(d), char(d));
lim = [-1 sx; sx 1];
fprintf('if lim(1,1)==-1 -> %d ; if lim(2,1)==-1 -> ', logical(lim(1,1)==-1));
if lim(2,1)==-1, fprintf('true\n'); else, fprintf('false\n'); end
x = 0.5; fprintf('isa(0.5,''sym'') = %d\n', isa(x,'sym'));
% cost of one symbolic convolution integral as in PIESIM_int_symbolic
syms tt
w = matlabFunction(sin(5*st)*exp(-st),'Vars',st);
tic; I = int(exp(-3.7*(tt-st))*w(st),st,[0,tt]); v = double(subs(I,tt,1)); ts = toc;
tic; q = integral(@(s) exp(-3.7*(1-s)).*w(s),0,1,'RelTol',1e-13,'AbsTol',1e-15); tq = toc;
fprintf('convolution integral: symbolic %.16g (%.3f s), integral %.16g (%.4f s), diff %.2e\n', v, ts, q, tq, abs(v-q));
tic; I = int(exp((-3.7+2i)*(tt-st))*w(st),st,[0,tt]); v = double(subs(I,tt,1)); ts = toc;
tic; q = integral(@(s) exp((-3.7+2i)*(1-s)).*w(s),0,1,'RelTol',1e-13,'AbsTol',1e-15); tq = toc;
fprintf('complex lambda: symbolic %s (%.3f s), integral %s, diff %.2e\n', num2str(v,16), ts, num2str(q,16), abs(v-q));
