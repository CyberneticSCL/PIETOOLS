%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIESIM.m     PIETOOLS 2025
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Please, contact Y. Peet at ypeet@asu.edu for support
%
% This function is PIESIM main driver
%
% This matlab function performs the following operations:
% 1) Checks if all inputs are defined and (if not) setting up default
% options
% 2) If the input structure is PDE or DDE: converts it to PIE problem
% 3) Discretizes the PIE operators with Chebyshev polynomials
% 4) Temporally integrates the corresponding spatially-discretized
%    equations (2 temporal schemes are possible: BDF
%    and analytical integraiton, selected by opts.intScheme)
% 5) If opts.plot='yes', outputs and plots the PDE/DDE and ODE solutions at a final time and
%    (if opts.intScheme=1) - plots the ODE solutions versus time
%
% Inputs:
% varargin - variable number of arguments (between 1 and 3)
% --- varargin has the form: {object_type, opts, uinput}
% Required:
% 1) varargin(1): data structure of the problem: PDE, DDE or PIE    
% --- object_type: mandatory input (PDE, DDE, or PIE structure)
% ----- PIE structure of the problem specifies PI operators,
%       {T,Tu,Tw, A, Bi, Ci, Dij} as fields (a 'pie_struct' object)
% ----- For any input structure, opts and uinput are
%       optional fields (defalut values will be used if not provided)
%
% Optional:
% --- varargin(2): opts - options for simulation parameters. 
%     If not provided, will be set to default values
% ------ opts is a structure with fields: 
%        {'N','tf','intScheme','Norder','dt','plot','ploteig','ifexact'}
% ------ N: order of polynomials used in spectral decomposition 
% ------ tf: final time of simulation
% ------ intScheme: time integration scheme (backward difference scheme if 
%        1, symbolic integration of analytical solution if 2)
% ------ Norder: order of time integration scheme (used only when 
%        intScheme=1, discretization order of backward difference scheme)
% ------ dt: time steps used in numerical time integration
% ------ plot: - option for plotting solution - returns solution plots if 'yes', no plots if 'no'
% ------ ploteig: option for plotting discrete eigenvalues of a discretized temporal propagator - returns eigenvalue plot if 'yes', no plot if 'no'
% ------ ifexact:  indicates whether a comparison of numerical solution with exact solution will be performed (if true) or not (if false). 
%        If opts.ifexact=true and opts.plot=`yes', the exact solution will be plotted against numerical solution
%------ dist: an optional flag that can take a value of `constant', `sin', or `sinc' - specifies a form of disturbance signal if disturbance is not defined by user. 
%------ control: an optional flag that can take a value of `constant', `sin', or `sinc' - specifies a form of control input signal if control input is not defined by user. 
%
% --- varargin(3): uinput - user-defined boundary inputs, forcing and 
%     initial conditions. If not provided, will be set to default values
% ------ uinput is a structure with fields: {'ic','w','exact'}
% ------ ic: initial conditions defined as a MATLAB symbolic object. ic consists of the following sub-fields:
%        ic.pde - initial conditions for the PDE states defined as symbolic functions of 'sx' (1D), or 'sx', 'sy' (2D) 
%        ic.pie - initial conditions for the PIE states defined as symbolic functions of 'sx' (1D), or 'sx', 'sy' (2D) 
%        ic.ode - initial conditions for the ODE states defined as scalars
% ------ w: external disturbances defined as a MATLAB symbolic object in 'st','sx' (1D), or 'st','sx','sy' (2D)
% ------ exact: only if opts.ifexact=true, then define exact solution as a
%        MATLAB symbolic object in 'st','sx' (1D), or 'st','sx','sy' (2D)
%
% Outputs: 
% 1) solution
% solution is a structure with the following fields
% --- solution.tf - scalar - actual final time of the solution
% --- solution.final.primary{1,2,3,4} - cell array containing all primary state solutions (ode and pde) at a final time
% --- solution.final.primary{1} - array of size n0 - ode (finite-dimensional) solutions at a final time 
% --- solution.final.primary{2} - array containing the solution for states that are only the functions of s1 - 
%      array of size (N(1)+1) x nx, nx - number of states depending only on s1
% --- solution.final.primary{3} - array containing the solution for states that are only the functions of s2 - 
%      array of size (N(2)+1) x ny, ny - number of states depending only on s2
% --- solution.final.primary{4} - array containing the solution for states that are the functions of two variables - 
% it is array of size (N(1)+1) x (N(2)+1) x n2, n2 - number of states depending on both s1 and s2
% --- solution.final.observed{1,2,3,4} - cell array containing final value of observed outputs 
% --- solution.final.observed{1} - array of size no0  - final value of finite-dimensional observed outputs
% --- solution.final.observed{2} - array containing final value of infinite-dimnesional 
%      observed outputs that are only the functions of s1 - 
%      array of size (N(1)+1) x nox, nox - number of outputs depending only on s1
% --- solution.final.observed{3} - array containing final value of infinite-dimnesional 
%      observed outputs that are only the functions of s2 - 
%      array of size (N(2)+1) x noy, noy - number of outputs depending
%      only on s2
% --- solution.final.observed{4} - array containing final value of observed outputs that are the functions of two variables - 
%      array of size (N(1)+1) x (N(2)+1) x no2, no2 - number of outputs depending on both s1 and s2
% --- solution.final.regulated{1,2,3,4} - cell array containing final value of regulatedd outputs 
% --- solution.final.regulated{1} - array of size nr0  - final value of finite-dimensional regulated outputs
% --- solution.final.regulated{2} - array containing final value of infinite-dimensional 
%      regulated outputs that are only the functions of s1 - 
%      array of size (N(1)+1) x nrx, nrx - number of outputs depending only on s1  
%      solution.final.regulated{3} - array containing final value of infinite-dimensional 
%      regulated outputs that are only the functions of s2 - 
%      array of size (N(2)+1) x nry, nry - number of outputs depending only on s2 
% --- solution.final.regulated{4} - array containing final value of regulated outputs that are the functions of two variables - 
% It is array of size (N(1)+1) x (N(2)+1) x nr2, nr2 - number of outputs depending on both s1 and s2
%
% IF OPTS.INTSCHEME=1 (BDF) OPTION, there are additional outputs
% --- solution.timedep.dtime - array of size 1 x Nsteps - array of temporal stamps (discrete time values) of the time-dependent solution
% --- solution.timedep.primary{1,2,3,4} - cell array containing all
% time-dependent primary state solutions (ode and pde)
% --- solution.timedep.primary{1} - array of size n0 x Nsteps - time-dependent solution of no ODE (finite-dimensional) states
% --- solution.timedep.primary{2} - array containing the solution for states that are only the functions of s1 - 
%      array of size (N(1)+1) x nx x Nsteps, nx - number of states depending only on s1
% --- solution.timedep.primary{3} - array containing the solution for states that are only the functions of s2 - 
%      array of size (N(2)+1) x ny x Nsteps, ny - number of states depending only on s2
% --- solution.timedep.primary{4} - array containing the solution for states that are the functions of two variables - 
%      array of size (N(1)+1) x (N(2)+1) x n2 x Nsteps, n2 - number of states depending on both s1 and s2
% --- solution.timedep.observed{1,2,3,4} - cell array containing time-dependent 
%      observed outputs 
% --- solution.timedep.observed[1} - array of size no0 x Nsteps -
%     time-dependent value of finite-dimensional observed outputs
% --- solution.timedep.observed{2} - array containing observed outputs that are only the functions of s1 - 
%     array of size (N(1)+1) x nox x Nsteps, nox - number of observed outputs depending only on s1
% --- solution.timedep.observed{3} - array containing observed outputs that are only the functions of s2 - 
%     array of size (N(2)+1) x noy x Nsteps, noy - number of observed outputs depending only on s2
% --- solution.timedep.observed{4} - array containing observed outputs that are the functions of two variables - 
%      array of size (N(1)+1) x (N(2)+1) x no2 x Nsteps, no2 - number of outputs depending on both s1 and s2
% --- solution.timedep.regulated{1,2,3,4} - array containing time-dependent infinite-dimnesional 
%      regulated outputs 
% --- solution.timedep.regulated{1} - array of size nr0 x Nsteps -
%     time-dependent value of finite-dimensional regulated outputs
% --- solution.timedep.regulated{2} - array containing regulated outputs that are only the functions of s1 - 
%     array of size (N(1)+1) x nrx x Nsteps, nrx - number of regulated outputs depending only on s1
% --- solution.timedep.regulated{3} - array containing regulated outputs that are only the functions of s2 -
%     array of size (N(2)+1) x nry x Nsteps, nry - number of regulated outputs depending only on s2
% --- solution.timedep.regulated{4} - array containing regulated outputs that are the functions of two variables -
%     array of size (N(1)+1) x (N(2)+1) x nr2 x Nsteps, nr2 - number of outptus depending on both s1 and s2
%
%  2) grid - physical grid of a primary state for plotting and post-processing
%      a) In 1D - grid is an array of size (N+1) x 1 containing spatial coordinates of the physical grid for
%  the primary solution
 %     b) In 2D - grid is a cell array of size 2x1, with the grid{1} containing spatial coordinates of the physical grid for
%  the primary solution along x direction (size N(1)+1), and grid{2} containing spatial coordinates of the physical grid for
%  the primary solution along y direction (size N(2)+1)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - PIESIM
%
% Copyright (C) 2026 PIETOOLS Team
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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% If you modify this code, document all changes carefully and include date
% authorship, and a brief description of modifications
%
% Initial coding YP  - 5/26/2021
% Changing inputs and outputs to allow PIEs to be sent as inputs directly -
% SS 9/20/2021 - moved to PIESIM_options_check
% YP 6/16/2022 - changed arguments in transform to solution to allow for different 
% LHS of PDE (T) and map (T0) operators (between fundamental and primary states) -
% needed, for example, for Orr-Sommerfeld equation
% DJ 10/10/2022 - Update for new terms format and command line parser.
% Batch format and old terms format can still be used, in which case
% opts.type is PDE_t or PDE_b.
% VJ 11/16/2025 - added support for cylindrical coordinate examples
% YP, DJ, MMP, 11/21/2026: Changes since PIETOOLS 2025: output time removed;
%   grid is the primary-state grid, an (N+1)x1 array in 1D, a 2x1 cell
%   {x grid; y grid} in 2D; a 'pie_struct' PIE is converted to structs of
%   its kernels (no operator class); infinite-dimensional inputs and outputs
%   are no longer an error; a field uinput.weight = k multiplies T, Tu, Tw
%   by s^k (new local function weightPIE; error with ODE states; maps in
%   PIE.misc.Tmap, Tumap, Twmap; was uinput.weighted, with T, Tw, B2 and
%   PIE.misc.T0, Tu, Tw); in 2D the weight is ignored with a warning; work
%   with the updated rescalePIE function.

function [solution, grid]=PIESIM(varargin)

% Check if options and uinput fields are defined
[opts, uinput]=PIESIM_options_check(varargin);

%--------------------------------------------------------------------
% Input check and conversion to PIE (if data structure is not PIE)
%--------------------------------------------------------------------


    if strcmp(opts.type,'PDE') || strcmp(opts.type,'PDE_t') || strcmp(opts.type,'PDE_b')
        PDE = varargin{1};
        % Check the inputs and define problem size
        [PDE, uinput, opts, psize] = PIESIM_input_check(PDE, uinput, opts);
        
        % Convert PDE to PIE
        PIE = convert_PIETOOLS_PDE(PDE,'pie');
        PIE_s = PIE;    % the pie_struct, rescaled below
        % Convert pie_struct to structs of its kernels, as used below       % YP, DJ, MMP, 11/21/2026
        if isa(PIE,'pie_struct'), PIE = pie2piesim(PIE); end                % YP, DJ, MMP, 11/21/2026

    elseif strcmp(opts.type,'DDE')
        DDE=varargin{1};

        % Convert DDE to PIE
        DDE = initialize_PIETOOLS_DDE(DDE); % error checking and preprocessing
        DDF = convert_PIETOOLS_DDE(DDE,'ddf');
        PIE = convert_PIETOOLS_DDF(DDF,'pie');
        PIE_s = PIE;    % the pie_struct, rescaled below
        % Convert pie_struct to structs of its kernels, as used below       % YP, DJ, MMP, 11/21/2026
        if isa(PIE,'pie_struct'), PIE = pie2piesim(PIE); end                % YP, DJ, MMP, 11/21/2026

        % Check the inputs and define problem size
        [PIE,uinput,opts,psize]=PIESIM_input_check(PIE,uinput,opts);
   
    elseif strcmp(opts.type,'PIE')
        PIE=varargin{1};
        PIE_s = PIE;    % the pie_struct, rescaled below
        % Convert pie_struct to structs of its kernels, as used below       % YP, DJ, MMP, 11/21/2026
        if isa(PIE,'pie_struct'), PIE = pie2piesim(PIE); end                % YP, DJ, MMP, 11/21/2026
        % Check the inputs and define problem size
        [PIE,uinput,opts,psize]=PIESIM_input_check(PIE,uinput,opts);
    end  
    
    % Rescale all the PIE operators to be in domain [-1,1]^d. PIE.dom stays 
    % the domain of the PDE, on which uinput is defined (read by 
    % PIESIM_initial_setup).
    if ~isa(PIE_s,'pie_struct')
        error("The PIE must be specified as a 'pie_struct' object.")
    end
    dom = PIE.dom;
    [PIE_s,var_map] = rescalePIE(PIE_s,[-1,1]);
    PIE = pie2piesim(PIE_s);
    PIE.dom = dom;

    % Weighted Formulation for cylindrical PDE examples, in the variable of
    % the PDE, s = offset + scale*s1
    if isfield(uinput, 'weight')
        if (psize.dim==1)
            PIE=weightPIE(PIE,uinput.weight,var_map);
        else
            disp('Warning: weighted formulation in 2D is not supported. Weight will be ignored.');
        end
    end
   
%-------------------------------------------------------------------------
% Set up initial conditions and boundary inputs for PIE from user-defined
% functions to the format required for PIE solution
%-------------------------------------------------------------------------

[uinput,psize]=PIESIM_initial_setup(uinput,psize,PIE,opts.type);

% Setup a spatial discretization of the initial conditions and the PIE 
% operators with the Chebyshev Galerkin method


if (psize.dim==1)
[Dop, coeff, gridall]=PIESIM_discretize_all(PIE, uinput, psize);
else
[Dop, coeff, gridall]=PIESIM_discretize_all_2D(PIE, uinput, psize);
end
% Solving in time for Chebyshev coefficients


disp('Setup completed: integrating in time');

solcoeff=PIESIM_time_integrate(psize, opts, uinput, coeff, gridall, Dop);



% Transform solution to physical space

if (psize.dim==1)
solution=PIESIM_transform_to_solution(psize, PIE, Dop, uinput, solcoeff, opts);
else
solution=PIESIM_transform_to_solution_2D(psize, PIE, Dop, uinput, gridall, solcoeff, opts);
end

% Define physical grids for plotting and output

if (psize.dim==1)
grid=gridall{1};
else
grid={gridall.x{1};gridall.y{1}};
end

% Output and plot results

if (psize.dim==1)
PIESIM_plot_solution(solution, psize, uinput, grid, opts);
else
PIESIM_plot_solution_2D(solution, psize, uinput, grid, opts);
end

end

% YP, DJ, MMP, 11/21/2026: BEGIN local function weightPIE
function PIE = weightPIE(PIE,k,var_map)
% Multiplies the left-hand side of the PIE equation by s^k and modifies the
% corresponding T, Tu, Tw and mapping operators.
% Inputs:
% 1) PIE - a PIE structure, whose operators T, Tu, Tw are 'struct' objects
%    of kernels (fields dim, Q2, R.R0, R.R1, R.R2) in the spatial variable
%    s1, with no ODE state (T.dim(1,1) = 0, else an error is thrown)
% 2) k - weight
% 3) var_map - struct returned by rescalePIE: the variable of the PDE is
%    s = var_map.offset + var_map.scale*s1
% All inputs are REQUIRED
% Outputs: PIE - a PIE with the left-hand side weighted by s^k, such that
% s^k T dot(x_f) + s^k Tw dot(w) + s^k Tu dot(u) = A x_f + B1 w + B2 u
% x = Tumap u + Twmap w + Tmap x
% Operators Tumap, Twmap, and Tmap are stored in the PIE.misc construct,
% while the weighted T, Tw and Tu operators are stored in the standard
% PIE constuct
% (weighting multiplies the kernels Q2, R0, R1, R2 of each operator by s^k)
%
% Initial coding: YP 1/7/2026

% Spatial variable s1 of the weight
pvar s1;

        % Initialize mapping operators to be unmodified PIE operators

        pvar s1;

        PIE.misc.Tmap = PIE.T;
        PIE.misc.Tumap = PIE.Tu;
        PIE.misc.Twmap = PIE.Tw;

        % Modify PIE operators that describe dynamics due to the multiplication
        % of the PDE by r^k (k=weight)

        % W*X for W = s^k I on L2: Q2, R0, R1, R2 of X times s^k; X must
        % have no R^n output, since W has no R^n input
        w = (var_map.offset(1)+var_map.scale(1)*s1)^k;
        for op = {'T','Tu','Tw'}
            X = PIE.(op{1});
            if X.dim(1,1)~=0
                error("The weight requires a PIE without ODE states.");
            end
            X.Q2 = w*X.Q2;
            X.R.R0 = w*X.R.R0;
            X.R.R1 = w*X.R.R1;
            X.R.R2 = w*X.R.R2;
            PIE.(op{1}) = X;
        end
end
% YP, DJ, MMP, 11/21/2026: END local function weightPIE
