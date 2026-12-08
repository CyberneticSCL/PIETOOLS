function dvar_sol = piesos_getsol(prog,dvar,is_recursive)
% DVAR_SOL = PIESOS_GETSOL(PROG,DVAR) returns the value of the operator or
% polynomial decision variable DVAR in the solved PIESOS program PROG.
%
% INPUTS
% - prog:       'struct' specifying a solved PIESOS optimization program,
%               in the format of an SOSTOOLS program;
% - dvar:       object of type 'polyopvar', 'tensopmat', 'tensopvar',
%               'intop', 'sdopvar', or 'dpvar', or a cell of such
%               objects, specifying a decision variable in the
%               optimization program, corresponding to a function,
%               operator, or just a matrix. A 'char' name of a decision
%               variable is also accepted. Empty objects, and objects of
%               type 'double', 'polynomial' or 'sopvar', which do not
%               contain decision variables, are returned as is;
% - is_recursive: (optional) logical, used to indicate the call to this
%               function comes from the function itself. Defaults to false;
%
% OUTPUTS
% - dvar_sol:   object of the same format as DVAR, with the decision
%               variables replaced by their values in the solved PIESOS
%               program;
%
% NOTES
% - An error is thrown if no solution was produced.
% - Solutions returned by the function may be meaningless if the problem
%   was found infeasible. A warning is thrown in this case.
%

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - piesos_getsol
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
% For support, contact M. Peet, Arizona State University at mpeet@asu.edu
% DJ, 11/24/2026: Initial coding;

% Check that the program structure is properly specified.
if ~isa(prog,'struct')
    error('PIESOS program structure should be specified as object of type ''struct''.')
end
if isempty(prog.solinfo.info)
    error('The specified PIESOS optimization program has not been solved; either ''piesos_solve'' has not been run, or no solution was produced.')
elseif ~isfield(prog.solinfo,'RRx') || isempty(prog.solinfo.RRx)
    % sossolve sets info but no point for a program it finds infeasible
    % before solving, or if the solver returns none
    error('piesos_getsol:noSolution','No solution was produced for the specified PIESOS optimization program: it was found to be infeasible.')
end
% If the solver reported infeasibility or a numerical error, RRx holds its
% last point, which need not satisfy the constraints. Warn once per call.
if nargin<3 || ~is_recursive
    sinfo = prog.solinfo.info;
    is_flagged = @(fld) isfield(sinfo,fld) && any(sinfo.(fld)(:));
    if is_flagged('pinf') || is_flagged('dinf') || is_flagged('numerr')
        warning('piesos_getsol:notCertified',['The solver reported infeasibility or a numerical error (pinf, dinf or numerr in prog.solinfo.info): ',...
            'the values returned are those of its last point, which need not satisfy the constraints.'])
    end
end

% Extract the solution.
if isa(dvar,'polyopvar')
    % The variable is a distributed polynomial
    % --> only the coefficients will be variable
    dvar_sol = dvar;
    dvar_sol.C = piesos_getsol(prog,dvar.C,true);
elseif isa(dvar,'tensopmat')
    dvar_sol = dvar;
    for j=1:numel(dvar.ops)
        dvar_sol.ops{j} = piesos_getsol(prog,dvar.ops{j},true);
    end
    dvar_sol.chkval = dvar.chkval;
elseif isa(dvar,'tensopvar')
    % The variable defines coefficients acting on distributed monomials
    dvar_sol = dvar;
    for j=1:numel(dvar.ops)
        dvar_sol.ops{j} = piesos_getsol(prog,dvar.ops{j},true);
    end
elseif isa(dvar,'cell')
    % A cell of variables is specified
    dvar_sol = cell(size(dvar));
    for k=1:numel(dvar)
        dvar_sol{k} = piesos_getsol(prog,dvar{k},true);
    end
elseif isempty(dvar) || isa(dvar,'double') || isa(dvar,'polynomial') || isa(dvar,'sopvar')
    % The variable is not really a variable at all;
    dvar_sol = dvar;
elseif isa(dvar,'dpvar') || ischar(dvar)
    % The variable is some decision variable, or linear combination of
    % decision variables.
    dvar_sol = sosgetsol(prog,dvar);
elseif isa(dvar,'sdopvar')
    % A PI operator with decision variables, e.g. a factor of c*x for a
    % 'dpvar' c
    dvar_sol = getsol_lpivar(prog,dvar);
elseif isa(dvar,'intop')
    % The variable is a functional operator
    % Solve the kernels, and declare the functional in terms of these
    dvar_sol = intop(piesos_getsol(prog,kernels(dvar),true),dvar.intmat,dvar.vars,dvar.dom);
else
    error("Variable of which to extract the solution should be specified as object of type 'polyopvar', 'tensopmat', 'tensopvar', 'intop', 'sdopvar' or 'dpvar'.")
end

end