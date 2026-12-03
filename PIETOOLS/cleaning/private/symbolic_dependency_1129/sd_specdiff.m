function sd_specdiff(P, out)
% SD_SPECDIFF(P,OUT) measures the replacements of symbolic differentiation in tree P against the
% exact derivatives of the Symbolic Math Toolbox:
% (1) spatial: PIESIM_diff_fun on a function handle (Chebyshev interpolant, differentiated) at
%     the N-p+1 Chebyshev-Gauss-Lobatto nodes where PIESIM samples the fundamental state
%     (N = 8 and 16), p = 0,...,4, for initial conditions of the PIESIM libraries;
% (2) temporal: the central difference of initial_setup (step 6.06e-6*max(1,|t|)) on 1000 points
%     of [1e-3,1] (BDF evaluates inputs at t = n*dt, n >= 1), for inputs of the libraries.
% Error: max |approx - exact| / max |exact| over the nodes (0 when the exact derivative is 0
% and the approximation is below 1e-13 in absolute value). Writes OUT/specdiff.tsv, OUT/fddiff.tsv.
sd_setup_path(P, false);
sx = sym('sx');  st = sym('st');
F = { 'sin(pi x) on [0.2,0.9]',                 sin(pi*sx),                               [0.2 0.9]
      'sin(5pi/4 x+pi/8) on [-1,1]',            sin(5*pi/4*sx+pi/8),                      [-1 1]
      '-x^2 on [-1,1]',                         -sx^2,                                    [-1 1]
      'x^10 on [0,1]',                          sx^10,                                    [0 1]
      'Gaussian sigma 0.2 on [-1,1]',           1/(0.2*sqrt(2*pi))*exp(-0.5*(sx/0.2)^2),  [-1 1]
      'J0(2.4048 x) on [1e-4,1] (ex. 39)',       besselj(0,2.4048*sx),                     [1e-4 1]
      'cos(x) on [0,2pi]',                      cos(sx),                                  [0 2*pi]
      'beam mode cosh-cos+k(sin-sinh), ex. 14', beam_mode(sx),                            [0 2] };
% Second column: the alternative on the grid PIESIM already uses – f sampled at the N+1 nodes of
% the primary state, its degree-N Chebyshev interpolant differentiated p times – compared at the
% coefficient level with what HEAD computes, fcht of the exact f^(p) at the N-p+1 nodes.
fid = fopen(fullfile(out,'specdiff.tsv'),'w');
fprintf(fid,'function\tN\tp\tnodes\trel_err_adaptive\trel_coef_err_gridN\tmax_exact\n');
for k = 1:size(F,1)
    f = matlabFunction(F{k,2},'Vars',{sx});  ab = F{k,3};
    for N = [8 16]
        for p = 0:4
            g = PIESIM_diff_fun(f, p, ab);
            x = 0.5*(ab(2)-ab(1))*cos(pi*(0:N-p)'/(N-p)) + 0.5*(ab(2)+ab(1));
            ex = double(subs(diff(F{k,2},sx,p), sx, x));
            ap = g(x) + zeros(size(x));
            mx = max(abs(ex));
            if mx==0, e = max(abs(ap)); if e<1e-13, e = 0; end, else, e = max(abs(ap-ex))/mx; end
            % grid-N alternative, coefficients
            xN = 0.5*(ab(2)-ab(1))*cos(pi*(0:N)'/N) + 0.5*(ab(2)+ab(1));
            c = fcht(f(xN) + zeros(N+1,1));
            for it = 1:p
                n = numel(c); dd = zeros(n+1,1);
                for j = n-1:-1:1, dd(j) = dd(j+2) + 2*j*c(j+1); end
                dd(1) = dd(1)/2;  c = dd(1:n-1)*(2/(ab(2)-ab(1)));
            end
            cex = fcht(ex);
            mc = max(abs(cex));
            if mc==0, e2 = max(abs(c)); if e2<1e-13, e2 = 0; end, else, e2 = max(abs(c-cex))/mc; end
            fprintf(fid,'%s\t%d\t%d\t%d\t%.3g\t%.3g\t%.3g\n', F{k,1}, N, p, N-p+1, e, e2, mx);
            fprintf('%-32s N %2d p %d: adaptive %.3g, grid-N coefficients %.3g (max |f^(p)| %.3g)\n', F{k,1}, N, p, e, e2, mx);
        end
    end
end
fclose(fid);
% temporal derivative by central differences
G = { 'sin(0.2pi) exp(-0.5pi^2 t)',  sin(pi*0.2)*exp(-0.5*pi^2*st)
      'sqrt(t+1)',                    sqrt(st+1)
      '0.5/sqrt(t+1)',                0.5/sqrt(st+1)
      't^5',                          st^5
      'exp(-t) sin(2 pi t)',          exp(-st)*sin(2*pi*st)
      'sin(5t) exp(-t)',              sin(5*st)*exp(-st)
      'Gaussian pulse c=1, sigma 0.2', 1/(0.2*sqrt(2*pi))*exp(-0.5*((-1-st)/0.2)^2)
      'sin(pi t)/(t+eps) (DEMO6)',    sin(pi*st)/(st+eps) };
fid = fopen(fullfile(out,'fddiff.tsv'),'w');
fprintf(fid,'input\trel_err\tmax_exact\n');
t = linspace(1e-3,1,1000);   % BDF evaluates inputs at t = n*dt, n >= 1
for k = 1:size(G,1)
    w = matlabFunction(G{k,2},'Vars',{st});
    h = @(t) 6.06e-6*max(1,abs(t));
    dw = @(t) (w(t+h(t)) - w(t-h(t)))./(2*h(t));
    ex = double(subs(diff(G{k,2},st), st, t));
    e = max(abs(dw(t)-ex))/max(abs(ex));
    fprintf(fid,'%s\t%.3g\t%.3g\n', G{k,1}, e, max(abs(ex)));
    fprintf('%-32s FD rel err %.3g\n', G{k,1}, e);
end
fclose(fid);
end

function m = beam_mode(sx)
% Fourth cantilever eigenmode of the 1D library, examples 14-16 (beta L = 10.996, L = 2)
beta = 5.497770367437734;  L = 2;
k = (cos(beta*L)+cosh(beta*L))/(sin(beta*L)+sinh(beta*L));
m = cosh(beta*sx)-cos(beta*sx)+k*(sin(beta*sx)-sinh(beta*sx));
end
