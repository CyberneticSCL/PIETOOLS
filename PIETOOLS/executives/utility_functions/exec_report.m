function exec_report(info,st,what,value,mismatch)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% EXEC_REPORT(INFO,ST,WHAT,VALUE,MISMATCH) prints the plain-language
% result of an executive, and warns when the certificate may not be
% trustworthy.
%
% INPUT
% - info:     'struct', the output of EXEC_INFO (status, certified, hist);
% - st:       'struct', the settings (not used at present);
% - what:     char, what was computed: 'stability', 'wellposedness',
%             'hinf', 'h2', 'hinf_cl_control', 'hinf_cl_estimator',
%             'h2_cl_control', 'h2_cl_estimator';
% - value:    (optional) double, the bound, for the norm bounds;
% - mismatch: (optional) logical, true when the numerical witness
%             contradicts the certificate (default false).
%
% The messages are always printed, whatever st.sop.verbose; the warning can
% be switched off with warning('off','PIETOOLS:uncertain'). The witness
% values and the solver information stay in INFO.
%
% The warning is raised when the certificate exists and mismatch is true,
% or the solver status is 'inaccurate', or the residual eta of the last
% pass is above 1e-6.
%
% For support, contact M. Peet, Arizona State University at mpeet@asu.edu

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - exec_report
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
% Initial coding DB, 12/08/2026

% Defaults of the optional inputs
if nargin<4,    value = NaN;        end
if nargin<5,    mismatch = false;   end

% No certificate: say so and stop
if ~info.certified
    fprintf('No result could be certified (solver status: %s). Check the solver information.\n',info.status);
    return
end

% The result message of WHAT, with the bound VALUE for the norm bounds
switch what
    case 'stability'
        fprintf('A stability certificate was successfully computed.\n');
    case 'wellposedness'
        fprintf('A well-posedness certificate was successfully computed.\n');
    case 'hinf'
        fprintf('An upper bound for the H_inf norm of the given system was successfully computed as: %.4f.\n',value);
    case 'h2'
        fprintf('An upper bound for the H_2 norm of the given system was successfully computed as: %.4f.\n',value);
    % The closed-loop bounds of the synthesis executives
    case 'hinf_cl_control'
        fprintf('An upper bound for the closed-loop H_inf norm with the controller was successfully computed as: %.4f.\n',value);
    case 'hinf_cl_estimator'
        fprintf('An upper bound for the closed-loop H_inf norm with the estimator was successfully computed as: %.4f.\n',value);
    case 'h2_cl_control'
        fprintf('An upper bound for the closed-loop H_2 norm with the controller was successfully computed as: %.4f.\n',value);
    case 'h2_cl_estimator'
        fprintf('An upper bound for the closed-loop H_2 norm with the estimator was successfully computed as: %.4f.\n',value);
    otherwise
        error('exec_report:what','Unknown result type ''%s''.',what);
end

% Residual of the last pass of the degree loop
eta = NaN;
if isfield(info,'hist') && ~isempty(info.hist),     eta = info.hist(end).eta;   end
% The warning: a witness mismatch, an inaccurate solve or a large residual
if mismatch || strcmp(info.status,'inaccurate') || (~isnan(eta) && eta>1e-6)
    warning('PIETOOLS:uncertain','The certificate may not be trustworthy, check the solver information.');
end
end
