function h2ref50()
% H2REF50: reference H2 norm of example 50 (PIETOOLS_PDDE_Ex), independent of
% any LPI. The PDE (help of the example)
%   x_t = x_ss - 20 x - 4 x(t-0.25) - 0.1 x(t-0.3) + s(s-pi) w(t),  s in [0,pi],
%   x(t,0) = x(t,pi) = 0,   z(t) = int_0^pi x(t,s) ds,
% is diagonal in the sine modes x = sum_k a_k(t) sin(k s): for each k
%   a_k' = -(k^2+20) a_k - 4 a_k(t-0.25) - 0.1 a_k(t-0.3) + b_k w,
%   b_k = (2/pi) int_0^pi s(s-pi) sin(k s) ds = -8/(pi k^3) (k odd, else 0),
%   z = sum_k c_k a_k,  c_k = int_0^pi sin(k s) ds = 2/k (k odd, else 0).
% The impulse response (w = delta, zero history) of each mode: a_k(0+) = b_k,
% then the free delay equation; ||G||_2^2 = int_0^inf z(t)^2 dt. Heun steps of
% h (the delays are multiples of h), modes k = 1, 3, ..., K, horizon T.
% MMP, 12/03/2026.
for cfg = [1e-4 6 21; 5e-5 6 41; 1e-4 10 41]'
    h = cfg(1);  T = cfg(2);  K = cfg(3);
    n = round(T/h);  d1 = round(0.25/h);  d2 = round(0.3/h);
    z = zeros(n+1,1);
    for k = 1:2:K
        lam = k^2 + 20;  b = -8/(pi*k^3);  c = 2/k;
        a = zeros(n+1,1);  a(1) = b;
        for i = 1:n
            ad1 = 0;  if i-d1 >= 1,  ad1 = a(i-d1);  end
            ad2 = 0;  if i-d2 >= 1,  ad2 = a(i-d2);  end
            f1 = -lam*a(i) - 4*ad1 - 0.1*ad2;
            ap = a(i) + h*f1;                                  % predictor
            bd1 = 0;  if i+1-d1 >= 1,  bd1 = a(i+1-d1);  end
            bd2 = 0;  if i+1-d2 >= 1,  bd2 = a(i+1-d2);  end
            f2 = -lam*ap - 4*bd1 - 0.1*bd2;
            a(i+1) = a(i) + h/2*(f1+f2);                       % corrector
        end
        z = z + c*a;
    end
    H2 = sqrt(trapz(z.^2)*h);
    fprintf('H2REF50 h %.0e, T %g, modes 1..%d: ||G||_2 = %.8f (|z(T)| = %.1e)\n',h,T,K,H2,abs(z(end)));
end
end
