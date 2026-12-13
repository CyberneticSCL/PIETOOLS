function KCop = int(Kop,vars,dom)
% KCOP = INT(KOP,VARS,DOM) returns the integral of the functional KOP over
% the variables VARS on the intervals DOM = [a1,b1;...;aN,bN]. The value
% of a functional is constant in every variable, so that
%   KCop = (b1-a1)*...*(bN-aN)*Kop.
% KCOP = INT(KOP) returns KOP, the integral over no variables.
%
% INPUTS
% - Kop:    m x n 'intop' object;
% - vars:   (optional) 1 x N 'cellstr', char or 'polynomial' (pvar)
%           array, the distinct variables of integration;
% - dom:    N x 2 'double' array, the interval [a,b] of each variable in
%           VARS. Must be given with VARS;
%
% OUTPUTS
% - KCop:   m x n 'intop' object, Kop times the volume of the domain;
%

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - int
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
% DJ, 12/05/2026: Initial coding;

if nargin==1
    KCop = Kop;
    return
elseif nargin<3
    error("Intervals of integration must be specified: a functional has no output variables to take them from.")
end
% The variables as a cellstr of distinct names, with an interval each
if isa(vars,'polynomial') && ispvar(vars)
    vars = pvar2varname(vars);
elseif ischar(vars)
    vars = {vars};
end
if ~iscellstr(vars) || numel(unique(vars))<numel(vars)
    error("Variables of integration must be specified as distinct names, in a 'cellstr' or an array of 'pvar' objects.")
elseif ~isnumeric(dom) || ~isequal(size(dom),[numel(vars),2])
    error("Intervals of integration must be specified as an N x 2 array, a row [a,b] for each of the N variables.")
end

% The integral of the constant value: Kop times the volume of the domain
fctr = prod(dom(:,2)-dom(:,1));
KCop = Kop;
if fctr~=1
    KCop = fctr*Kop;
end

end
