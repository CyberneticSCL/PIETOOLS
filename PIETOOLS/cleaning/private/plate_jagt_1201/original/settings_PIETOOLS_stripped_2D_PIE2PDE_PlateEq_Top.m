%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%]
% settings_PIETOOLS_stripped_2D.m     PIETOOLS 2022a
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function settings = settings_PIETOOLS_stripped_2D(varargin)
% Settings file for very simple LPIs in two spatial variables.
%
% Complexity/accuracy of LPIs increases with the settings files as:
% extreme < stripped < light < heavy < veryheavy

%
% For support, contact M. Peet, Arizona State University at mpeet@asu.edu
% or D. Jagt at djagt@asu.edu

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Copyright (C)2025 PIETOOLS Team
%
% This program is free software; you can redistribute it and/or modify
% it under the terms of the GNU General Public License as published by
% the Free Software Foundation; either version 2 of the License, or
% (at your option) any later version.
%
% This program is distributed in the hope that it will be useful,
% but WITHOUT ANY WARRANTY; without even the implied warranty of
% MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
% GNU General Public License for more details.
%
% You should have received a copy of the GNU General Public License
% along with this program; if not, write to the Free Software
% Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA  02111-1307  USA
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% If you modify this code, document all changes carefully and include date
% authorship, and a brief description of modifications
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% DEVELOPER LOGS:
% If you modify this code, document all changes carefully and include date
% authorship, and a brief description of modifications
%
% Initial coding MP, SS, DJ - 02_21_2022

% % % Internal variables:
%                 0 |           y |          nu |         y*nu
%          ---------|-------------|-------------|-----------------
%                 x |         x*y |        x*nu |       x*y*nu
%          ---------|-------------|-------------|-----------------
%                tt |        tt*y |       tt*nu |      tt*y*nu 
%          ---------|-------------|-------------|-----------------
%              x*tt |      x*tt*y |     x*tt*nu |    x*tt*y*nu 


use_lpi_ineq = false;

% % Set default options for these settings.
use_psatz = false;  % Set to true to add a psatz term when enforcing operator positivity.
no_int = false;     % Set to true to exclude any integral-type operator.
no_mult = false;    % Set to true to exclude any multiplier-type operator.
full_int = false;    % Set to true to include only full integrals.
is_sep = false;      % Set to true to enforce the operator to be separable.
unif_mult = false;  % Set to true to enforce multiplier operators to be uniform.
dval = 1;

% % Check if alternative options are specified.
if nargin>0
    for jj=1:nargin
        if ~isa(varargin{jj},'char')
            if isdouble(varargin{jj}) && isscalar(varargin{jj})
                dval = varargin{jj};
            else
                error("Inputs must be of type 'char', specifying either 'no_int', 'no_mult', 'full_int', or 'is_sep'.")
            end
        elseif strcmp(varargin{jj},'no_int')
            no_int = true;
        elseif strcmp(varargin{jj},'yes_int')
            no_int = false;
        elseif strcmp(varargin{jj},'no_mult')
            no_mult = true;
        elseif strcmp(varargin{jj},'yes_mult')
            no_mult = false;
        elseif strcmp(varargin{jj},'full_int')
            full_int = true;
        elseif strcmp(varargin{jj},'part_int')
            full_int = false;
        elseif strcmp(varargin{jj},'is_sep')
            is_sep = true;
        elseif strcmp(varargin{jj},'unif_mult')
            unif_mult = true;
        elseif strcmp(varargin{jj},'lpi_ineq') || strcmp(varargin{jj},'sosineq')
            use_lpi_ineq = true;
        elseif strcmp(varargin{jj},'lpi_eq') || strcmp(varargin{jj},'soseq')
            use_lpi_ineq = false;
        else
            error(['Unrecognized option: "',varargin{jj},'"'])
        end
    end
end
if no_int && no_mult
    error("Specifying both 'no_int' and 'no_mult' is prohibited; this won't leave any operator!")
end
if is_sep
    % If the operator must be separable, it cannot include any partial
    % integrals.
    full_int = true;
end
settings.is2D = 1;

degs_1d = dval*[0,3,3,6];
degs = degs_1d+degs_1d';
%degs = max(degs_1d,degs_1d');
deg_plus = 2;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Set options for the Lyapunov Function V = <x,Px>
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% % Set degrees of the monomials 
% % [Zx^o; Zx^a; Zx^b; 
% %  Zy^o; Zy^a; Zy^b; 
% %  Z2^oo; Z2^ao; Z2^bo; Z2^oa; Z2^ob; Z2^aa; Z2^ba; Z2^ab; Z2^bb];
% % defining the 2D PI operator P = Z'*Q*Z where Q>0 is positive definite.
% % See the "poslpivar_2d" header for more details.

% NOTE: The resulting operator is comprised of squares of these monomials
% --> degrees will be doubled.
% NOTE: Unless the 2D PDE is coupled to 1D PDEs, degrees dx and dy will not
% contribute.

% Monomials in just the first spatial variable x
dx = {degs(2,1); degs(2:4,1); degs(2:4,1)};     % {Zx^o(x); Zx^a(x,tt); Zx^b(x,tt)}
  
% Monomials in just the second spatial variable y
dy = {degs(1,2), degs(1,2:4), degs(1,2:4)};     % {Zy^o(y); Zy^a(y,nu); Zy^b(y,nu)}
  
% Monomials in both spatial variables
d2 = {degs(1:2,1:2), degs(1:2,1:4), degs(1:2,1:4);...
      degs(1:4,1:2), degs, degs;...      
      degs(1:4,1:2), degs, degs};

if unif_mult
    % Assume multiplier to be uniform in space.
    dx{1} = 0;  dy{1} = 0;      d2{1} = [0,0;0,0];
end

% Set degrees of potential indefinite operator defining V
settings.LF_deg.dx = dx;
settings.LF_deg.dy = dy;
settings.LF_deg.d2 = d2;

% Set degrees of PSD operator defining V
% NOTE: The actual operator will have double these degrees.
settings.LF_pos_deg.dx = dx;
settings.LF_pos_deg.dy = dy;
settings.LF_pos_deg.d2 = cellfun(@(a) a+[0,3*ones(1,size(a,2)-1)]+[0;3*ones(size(a,1)-1,1)],d2,'UniformOutput',false);
settings.LF_pos_deg.d2{2,2} = max([0,2,3,4],[0,2,3,4]');
%settings.LF_pos_deg.d2{2,2} = [0,2,3,3]+[0,2,3,3]';
settings.LF_pos_deg.d2{2,3} = settings.LF_pos_deg.d2{2,2};
settings.LF_pos_deg.d2{3,2} = settings.LF_pos_deg.d2{2,2};
settings.LF_pos_deg.d2{3,3} = settings.LF_pos_deg.d2{3,3};

settings.LF_use_ineq = use_lpi_ineq;
%settings.LF_use_ineq = true;

% % Should we exclude any parameters (monomials), or require separability?
if full_int
    settings.LF_opts.sep = ones(6,1);
else
    settings.LF_opts.sep = [0;  % Set 1 to enforce Rxx{2}=Rxx{3}
                            0;  % Set 1 to enforce Ryy{2}=Ryy{3}
                            0;  % Set 1 to enforce R22{2,1}=R22{3,1}
                            0;  % Set 1 to enforce R22{1,2}=R22{1,2}
                            0;  % Set 1 to enforce R22{2,2}=R22{3,2}, R22{2,3}=R22{3,3}
                            0]; % Set 1 to enforce R22{2,2}=R22{2,3}, R22{3,2}=R22{3,3}
end
                    
% Set "exclude" value j equal to 1 to set Z(j)=0 in definition of P=Z'*Q*Z,
% where Z is defined by the 16 monomials
% [1;
%  Zx^o; Zx^a; Zx^b; 
%  Zy^o; Zy^a; Zy^b; 
%  Z2^oo; Z2^ao; Z2^bo; Z2^oa; Z2^ob; Z2^aa; Z2^ba; Z2^ab; Z2^bb];
% settings.LF_opts.exclude = [0,...
%                             0,0,0,...
%                             0,0,0,...
%                             0,0,0,0,0,0,0,0,0]; 
settings.LF_opts.exclude = {0,0,0,0; 
                            0,[0,0,0],0,[0,0,0];
                            0,0,[0,0,0],[0,0,0];
                            0,[0,0,0],[0,0,0],[0,0,0;0,0,0;0,0,0]};
if is_sep
    % Exclude all operators that prohibit the operator from being separable.
    settings.LF_opts.exclude{2,2} = [0,0,1];
end
if no_mult
    % Exclude all multiplier-type operators.
    settings.LF_opts.exclude{2,2}(1) = 1;
    settings.LF_opts.exclude{2,4}(1) = 1;
    settings.LF_opts.exclude{3,3}(1) = 1;
    settings.LF_opts.exclude{3,4}(1) = 1;
    settings.LF_opts.exclude{4,2}(1) = 1;
    settings.LF_opts.exclude{4,3}(1) = 1;
    settings.LF_opts.exclude{4,4}([1;2;3;4;7]) = 1;
elseif no_int
    % Exclude all integral-type operators in 3-PI structures.
    %settings.LF_opts.exclude([5;7;9;10;13]) = {1};
    settings.LF_opts.exclude([6;8;11;12;14;15]) = {[0,1,1]};
    %settings.LF_opts.exclude([14;15]) = {[1,1,1]};
    settings.LF_opts.exclude(16) = {[0,1,1;1,1,1;1,1,1]};
end

% % Should we add a Psatz term to require only local feasibility?
settings.LF_use_psatz = 0;
% if use_psatz
%     settings.LF_use_psatz = [0;2];  % But perhaps add an operator P=P+P2 where P2 does use Psatz
% end

% % We distinguish two psatz options:
% 1. Require P2>0 on square domain (x,y)\in[a,b]x[c,d]
settings.Rop_opts_psatz{1}.psatz = 1;
% Otherwise, use the same settings as for P
settings.Rop_opts_psatz{1}.sep = settings.LF_opts.sep;
settings.Rop_opts_psatz{1}.exclude = settings.LF_opts.exclude;
settings.Rop_deg_psatz{1} = settings.LF_deg;

% 2. Require P2>0 on circle (x,y)\in {(x-0.5*(a+b))^2 + (y-0.5*(c+d))^2 <= r^2}
settings.Rop_opts_psatz{2}.psatz = 2;
% Otherwise, use the same settings as for P
settings.Rop_opts_psatz{2}.sep = settings.LF_opts.sep;
settings.Rop_opts_psatz{2}.exclude = settings.LF_opts.exclude;
settings.Rop_deg_psatz{2} = settings.LF_deg;



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Set options for the indeterminate PI variable Z
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% In controller and estimator synthesis, the LPI depends on an additional,
% indeterminate variable Z, related to the optimal controller/estimator. We
% define this variable using the same monomials as for positive variables,
% but the indeterminate variable is not quadratic in these monomials.

% Monomials in just the first spatial variable x
Zop_dx = {2*dx{1};   2*dx{2};   2*dx{3}};
  
% Monomials in just the second spatial variable y
Zop_dy = {2*dy{1},   2*dy{2},   2*dy{3}};
  
% Monomials in both spatial variables
Zop_d2 = {2*d2{1,1},   2*d2{1,2},   2*d2{1,3};
          2*d2{2,1},   2*d2{2,2},   2*d2{2,3};
          2*d2{3,1},   2*d2{3,2},   2*d2{3,3}};
      
settings.Zop_deg.dx = Zop_dx;
settings.Zop_deg.dy = Zop_dy;
settings.Zop_deg.d2 = Zop_d2;

% For this operator, we can also enforce separability
settings.Zop_opts.sep = [0;  % Set 1 to enforce Rxx{2}=Rxx{3}
                         0;  % Set 1 to enforce Ryy{2}=Ryy{3}
                         0;  % Set 1 to enforce R22{2,1}=R22{3,1}
                         0;  % Set 1 to enforce R22{1,2}=R22{1,2}
                         0]; % Set 1 to enforce R22{2,2}=R22{3,2}=R22{2,3}=R22{3,3}
             
% We can require the parameters defining Zop to not vary in space, setting
% all degrees dx, dy and d2 to zero (independent of the values specified
% above).
settings.Zop_opts.isscalar = 0;     % Set to 1 for constant parameters

% We can also require Zop to be a multiplier operator, excluding any
% integrator terms. 
settings.Zop_opts.ismultiplier = 1; % Set to 1 to exclude integrators



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Set options for the LPI inequality constraint
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% We can enforce the inequality in two ways: using sosineq, or using soseq

% Establish if the user has already requested sosineq to be used
% if evalin('base','exist(''sosineq_on'',''var'')') 
%     use_sosineq = evalin('base','sosineq_on');
% elseif evalin('base','exist(''use_sosineq'',''var'')') 
%     use_sosineq = evalin('base','use_sosineq');
% else
%     use_sosineq = 0;
% end
settings.use_lpi_ineq = use_lpi_ineq;



% Declare degrees and options for use of lpi_eq
% Monomials in just the first spatial variable x
Dupx = deg_plus;
eq_dx = {Dupx+dx{1};   Dupx+dx{2};   Dupx+dx{3}};

% Monomials in just the second spatial variable y
Dupy = deg_plus;
eq_dy = {Dupy+dy{1},   Dupy+dy{2},   Dupy+dy{3}};

% Monomials in both spatial variables
Dup2 = deg_plus;
eq_d2 = {Dup2+d2{1,1},   Dup2+d2{1,2},   Dup2+d2{1,3};
         Dup2+d2{2,1},   Dup2+d2{2,2},   Dup2+d2{2,3};
         Dup2+d2{3,1},   Dup2+d2{3,2},   Dup2+d2{3,3}};
%eq_d2{2,2} = [0,3,3,3;3,4,4,4;3,4,4,4;3,4,4,4];
%eq_degs_1d = degs_1d+deg_plus;
%eq_degs_1d = degs_1d+deg_plus+1;
eq_degs_1d = [0,3,3,4];
eq_d2{1,2} = eq_degs_1d + [0;0];
eq_d2{1,3} = eq_d2{1,2};
eq_d2{2,1} = eq_d2{1,2}';
eq_d2{3,1} = eq_d2{2,1};
eq_d2{2,2} = max(eq_degs_1d,eq_degs_1d');
%eq_d2{2,2} = eq_degs_1d+eq_degs_1d';
eq_d2{3,2} = eq_d2{2,2};
eq_d2{2,3} = eq_d2{2,2};
eq_d2{3,3} = eq_d2{2,2};

settings.diff_deg.dx = eq_dx;
settings.diff_deg.dy = eq_dy;
settings.diff_deg.d2 = eq_d2;

% Will we add a Psatz term?
if use_psatz
    settings.diff_opts.psatz = 2;
    for j=1:length(settings.diff_opts.psatz)
        
        % Monomials in just the first spatial variable x
        eq_dx_psatz = cellfun(@(a) max(a-1,zeros(size(a))),eq_dx,'UniformOutput',false);
        eq_dy_psatz = cellfun(@(a) max(a-1,zeros(size(a))),eq_dy,'UniformOutput',false);
        eq_d2_psatz = cellfun(@(a) max(a-1,zeros(size(a))),eq_d2,'UniformOutput',false);
    
        settings.diff_deg_psatz{j}.dx = eq_dx_psatz;
        settings.diff_deg_psatz{j}.dy = eq_dy_psatz;
        settings.diff_deg_psatz{j}.d2 = eq_d2_psatz;
    end
else
    settings.diff_opts.psatz = 0;
end

end