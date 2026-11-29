% Semantic check of the 9PI line- and area-integral discretizations,
% v5.0 (PIESIM_9PI2Mat_cheb_opint_discretize_line/_area) versus HEAD
% (PIESIM_9PI_opint_line/area_discretize_2D + PIESIM_Mat_Truncate).
% Kernel R = 1. Reference: exact Chebyshev integration matrices built here
% from quadrature, independent of PIESIM. Coefficient vectors: x index fastest.
here = fileparts(mfilename('fullpath'));
restoredefaultpath;                         % keep the live repository off the path
N = 6;  M = N+1;
z = cos(pi*(0:M)/M)';                       % M+1 CGL nodes, exact for degree <= M
Tz = cos(acos(z)*(0:M));                    % (M+1) x (M+1) Chebyshev design matrix
Jm = zeros(N+1);  Jp = zeros(N+1);          % int_{-1}^{s} T_k,  int_{s}^{1} T_k
for k = 0:N
    f  = @(t) cos(k*acos(max(min(t,1),-1)));
    Fm = arrayfun(@(b) integral(f,-1,b,'AbsTol',1e-14,'RelTol',1e-13), z);
    Fp = arrayfun(@(a) integral(f,a, 1,'AbsTol',1e-14,'RelTol',1e-13), z);
    cm = Tz\Fm;  cp = Tz\Fp;
    Jm(:,k+1) = cm(1:N+1);  Jp(:,k+1) = cp(1:N+1);   % orders above N dropped
end
I = eye(N+1);
keep = @(p) reshape((0:N)'<=N-p & (0:N)<=N-p,[],1);  % k_x<=N-p, k_y<=N-p
var1 = struct('varname',{{'s1'},{'s2'}});
var2 = struct('varname',{{'s1_dum'},{'s2_dum'}});
fprintf('%-26s %5s %5s %11s %11s %11s %11s\n','case','prow','pcol', ...
        'old A','old A_ns','new A','new A_2PDE');
cases = {'line x, [-1,x]','x',-1; 'line x, [x,1]','x',1; ...
         'line y, [-1,y]','y',-1; 'line y, [y,1]','y',1; ...
         'area [-1,x]x[-1,y]','a',[-1 0;-1 0]; 'area [x,1]x[y,1]','a',[0 1;0 1]};
for c = 1:size(cases,1)
    dir = cases{c,2};  sg = cases{c,3};
    switch dir
        case 'x', if sg<0, E = kron(I,Jm); else, E = kron(I,Jp); end
        case 'y', if sg<0, E = kron(Jm,I); else, E = kron(Jp,I); end
        case 'a', Jx = Jm; if sg(1,1)~=-1, Jx = Jp; end
                  Jy = Jm; if sg(2,1)~=-1, Jy = Jp; end
                  E = kron(Jy,Jx);
    end
    for prow = [0 2]
    for pcol = [0 2]
        rs = N-prow+1;  cs = N-pcol+1;
        Ens = E(:,keep(pcol));  Ea = Ens(keep(prow),:);
        addpath(fullfile(here,'v50code'));
        if dir=='a'
            [Ao,Aons] = PIESIM_9PI2Mat_cheb_opint_discretize_area(N,1,rs,cs,var1,var2,sg);
        else
            [Ao,Aons] = PIESIM_9PI2Mat_cheb_opint_discretize_line(N,1,rs,cs,var1,var2,dir,sg);
        end
        rmpath(fullfile(here,'v50code'));  addpath(fullfile(here,'headcode'));
        if dir=='a'
            Af = PIESIM_9PI_opint_area_discretize_2D([N N],1,var1,var2,sg);
        else
            Af = PIESIM_9PI_opint_line_discretize_2D([N N],1,var1,var2,dir,sg);
        end
        An2 = PIESIM_Mat_Truncate(Af,[N N],[pcol;pcol],'col');
        An  = PIESIM_Mat_Truncate(An2,[N N],[prow;prow],'row');
        rmpath(fullfile(here,'headcode'));
        % err: inf-norm difference, Inf on a size mismatch
        fprintf('%-26s %5d %5d %11.2e %11.2e %11.2e %11.2e\n',cases{c,1},prow,pcol, ...
            err(Ao,Ea), err(Aons,Ens), err(An,Ea), err(An2,Ens));
    end
    end
end

function e = err(X,Y)
% inf-norm of X-Y; Inf when the sizes differ
if ~isequal(size(X),size(Y)), e = Inf; else, e = norm(X-Y,inf); end
end
