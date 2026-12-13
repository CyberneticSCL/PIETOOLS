function prog_sol = lpisolve(prog,opts)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PROG_SOL = LPISOLVE(PROG,OPTS) takes an LPI program structure 'prog', and
% solves the SDP it poses with options 'opts', returning the solved LPI
% program structure.
%
% INPUT
% - prog:       An LPI program structure (based on SOSTOOLS structure)
%               specifying an LPI to solve;
% - opts:       (optional) 'struct' of options to be passed to SOSTOOLS for
%               solving the optimization program specified by lpi; or an
%               LPI settings structure, whose field sos_opts is used.
%               Default: prog.settings.sos_opts, else the solver defaults.
%               An empty field solver is set to 'mosek' when mosekopt is
%               on the path, else to 'sedumi'. Without a field rescale_b,
%               rescale_b = true is passed, so that b is scaled to unit
%               norm for the solve;
%
% OUTPUT
% - prog_sol:   'struct', the solved LPI program;
%
% NOTES:
% For support, contact M. Peet, Arizona State University at mpeet@asu.edu,
% S. Shivakumar at sshivak8@asu.edu, or D. Jagt at djagt@asu.edu

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Copyright (C)2024  M. Peet, S. Shivakumar, D. Jagt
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
% DJ, 10/18/2024 - Initial coding
% MMP, DJ, 12/11/2026: Changes since PIETOOLS 2025: OPTS may be a settings
%   structure (its field sos_opts is used); without OPTS, the options are
%   prog.settings.sos_opts if present, else the solver defaults; an empty
%   solver field is set to 'mosek' when mosekopt is on the path, else to
%   'sedumi'; without a field rescale_b, rescale_b = true is passed, so
%   that b is scaled to unit norm; help and comments revised.

% % Solve using 'sossolve' with desired settings, if specified.
% if nargin>=2                                                              % MMP, DJ, 12/11/2026 (was)
%     prog_sol = sossolve(prog,opts);                                       % MMP, DJ, 12/11/2026 (was)
% else                                                                      % MMP, DJ, 12/11/2026 (was)
%     prog_sol = sossolve(prog);                                            % MMP, DJ, 12/11/2026 (was)
% end                                                                       % MMP, DJ, 12/11/2026 (was)
% The options: OPTS; sos_opts of a settings structure OPTS; without OPTS,   % MMP, DJ, 12/11/2026
% sos_opts of prog.settings; else none (the solver defaults)                % MMP, DJ, 12/11/2026
if nargin<2 || isempty(opts)                                                % MMP, DJ, 12/11/2026
    opts = [];                                                              % MMP, DJ, 12/11/2026
    if isfield(prog,'settings') && isfield(prog.settings,'sos_opts')        % MMP, DJ, 12/11/2026
        opts = prog.settings.sos_opts;                                      % MMP, DJ, 12/11/2026
    end                                                                     % MMP, DJ, 12/11/2026
elseif isfield(opts,'sos_opts')                                             % MMP, DJ, 12/11/2026
    opts = opts.sos_opts;                                                   % MMP, DJ, 12/11/2026
end                                                                         % MMP, DJ, 12/11/2026
% An empty solver resolved: MOSEK when mosekopt is on the path, else        % MMP, DJ, 12/11/2026
% SeDuMi; the solver call refuses ''                                        % MMP, DJ, 12/11/2026
if isstruct(opts) && isfield(opts,'solver') && isempty(opts.solver)         % MMP, DJ, 12/11/2026
    if ~isempty(which('mosekopt')),     opts.solver = 'mosek';              % MMP, DJ, 12/11/2026
    else,                               opts.solver = 'sedumi';             % MMP, DJ, 12/11/2026
    end                                                                     % MMP, DJ, 12/11/2026
end                                                                         % MMP, DJ, 12/11/2026
% Scale b to unit norm unless OPTS says otherwise
if ~isfield(opts,'rescale_b'),  opts.rescale_b = true;  end                 % MMP, DJ, 12/11/2026
% Solve the program, with the options when there are any
if isempty(opts),   prog_sol = sossolve(prog);                              % MMP, DJ, 12/11/2026
else,               prog_sol = sossolve(prog,opts);                         % MMP, DJ, 12/11/2026
end                                                                         % MMP, DJ, 12/11/2026

end