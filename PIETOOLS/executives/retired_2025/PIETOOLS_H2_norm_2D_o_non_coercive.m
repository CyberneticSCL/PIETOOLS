function varargout = PIETOOLS_H2_norm_2D_o_non_coercive(varargin) %#ok<STOUT> the call only errors
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS_H2_NORM_2D_O_NON_COERCIVE - an executive of PIETOOLS 2025,
% retired. A call stops with an error that gives the call of this release:
%
%   PIETOOLS 2025:
%     [prog,W,gam,R,Q] = PIETOOLS_H2_norm_2D_o_non_coercive(PIE,settings,options)
%   this release:
%     [prog,W,gam,R,Q,info] = PIETOOLS_H2_norm(PIE,settings,'o')
%
% The form 'o' poses the LPI of PIETOOLS_H2_norm_2D_o_non_coercive. The
% executive takes a PIE in any number of spatial variables; the solver
% status is info.status. The 2025 input OPTIONS.h2, a fixed bound, is not
% taken: PIETOOLS_H2_norm minimizes the bound.
%
% See also PIETOOLS_H2_norm, LPISETTINGS.
%
% For support, contact M. Peet, Arizona State University at mpeet@asu.edu
%
% PIETOOLS - PIETOOLS_H2_norm_2D_o_non_coercive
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
% Initial coding MMP, 11/28/2026

% The LPI of this executive of PIETOOLS 2025 is posed by an executive of
% this release: stop with the call that poses it.
error('PIETOOLS_H2_norm_2D_o_non_coercive:retired', ...
    ['PIETOOLS_H2_norm_2D_o_non_coercive is an executive of PIETOOLS ' ...
     '2025. Call [prog,W,gam,R,Q,info] = ' ...
     'PIETOOLS_H2_norm(PIE,settings,''o''): the form ''o'' poses the ' ...
     'same LPI. The executive takes a PIE in any number of spatial ' ...
     'variables; the solver status is info.status. The 2025 input ' ...
     'OPTIONS.h2, a fixed bound, has no counterpart: ' ...
     'PIETOOLS_H2_norm minimizes the bound.']);
end
