function display(PDE,name)
% display(PDE,name) 
% Displays in the command window the PDE defined by the
% pde_struct object "PDE", with name "name".
%
% INPUTS:
% PDE:  A pde_struct class object, defining a PDE.
% name: char, the name of the variable, used in the hint "name.C{i,j}" on
%       extracting coefficients; defaults to the name of the input.
% 
% OUTPUTS:
% Command line display of PDE, as well as the output equations and BCs.
% 
% NOTES:
% - Although spatial variable names may be specified in the PDE structure,
%   these will not be used in the display. Instead, s_i will be used to
%   denote primary variables, and gamma_i to denote dummy variables.
% - Coefficient matrices term{j}.C will not be shown, unless they are a
%   constant scalar value. If they are matrix-valued and/or polynomial, "C"
%   will be used to denote the factor, to avoid the expression from getting
%   too messy. A hint below the display gives the call that extracts it.
% - Display is only possible for initialized PDEs, as the fields x_tab
%   through BC_tab constructed in the initialization are used to
%   establish variable dependence of the different states, inputs, and
%   outputs. An unfinished PDE will likely produce issues in the
%   initialization function, so only complete systems can be displayed.
%   A PDE that is not initialized gets a crude display, term by term.
%
% For support, contact M. Peet, Arizona State University at mpeet@asu.edu,
% S. Shivakumar at sshivak8@asu.edu, or D. Jagt at djagt@asu.edu

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Copyright (C)2022  PIETOOLS Team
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
%
% For support, contact M. Peet, Arizona State University at mpeet@asu.edu
% Initial coding DJ - 07/08/2022
% DJ, 06/10/2024:  Allow crude display of non-initialized PDE structures;
% DJ, 01/03/2025: Update to assume a loose PDE variable is specified as a
%                   single free term, see also update to "pde_var";
% MMP, DJ, 12/11/2026: Changes since PIETOOLS 2025: name defaults to the
%   name of the input variable and names it in the hint on extracting
%   coefficients C_ij, also in the crude display; help and comments revised.

% Name of the PDE, used in the hint "name.C{i,j}"
if nargin<2
    name = '';
end
if isempty(name),   name = inputname(1);    end                             % MMP, DJ, 12/11/2026

% Full display of an initialized PDE, crude display otherwise
if PDE.is_initialized
    display_PDE(PDE,name);
else
    display_PDE_crude(PDE,name);                                            % MMP, DJ, 12/11/2026
% else
%     try PDE = initialize(PDE,true);
%         display_PDE(PDE,name);
%     catch me
%         disp(PDE);
%     end
end

return