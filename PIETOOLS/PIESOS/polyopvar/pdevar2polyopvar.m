function x = pdevar2polyopvar(u,PIE,form)
% X = PDEVAR2POLYOPVAR(U) takes a 'pde_struct' object U, declared with
% pde_var, representing a state variable, and returns a 'polyopvar'
% object X representing the same state.
% X = PDEVAR2POLYOPVAR(U,PIE) gives X the name of the state U as it appears
% in the PIE, accounting for relabeling performed by 'initialize'.
% X = PDEVAR2POLYOPVAR(U,PIE,'pie') returns instead the state U in terms
% of the PIE state, U = T_pde*PIE.x for T_pde = PIE.pie2pde.T.
%
% INPUTS
% - u:  'pde_struct' object representing a single state variable, which
%       may be vector-valued; or a vertical stack [u1;u2;...] of such
%       states, giving the stack of their outputs;
% - PIE: (optional) 'npie_struct' or 'pie_struct' object, a PIE returned
%       by convert for a PDE in the state u;
% - form: (optional) 'pie', to express u in terms of the PIE state;
%
% OUTPUTS
% - x:  1 x 1 'polyopvar' object representing a distributed polynomial
%       variable, of the same vector size as the input, depending on the
%       same independent (spatial) variables as the input, defined on
%       the same domain; with PIE, on the variables of u in the PIE.
%       With 'pie', instead the 'polyopvar' object T_pde(rows,:)*PIE.x,
%       for rows the rows of u in T_pde, in the PIE states PIE.x;
%
% NOTES
% - The PIE names the PDE states x1, x2, ... in the order of their IDs,
%   not 'x<ID>'. Functionals of x that are passed with the PIE to e.g.
%   Liediff or piesos_LF must use the names of the PIE.
% - With 'pie', x is u as in PIE.x_pde = T_pde*PIE.x. An error is thrown if
%   u also depends on the inputs of the PIE (an input in a BC of u).
% - With PIE, x is in the spatial variables of the PIE, which convert may
%   merge or rescale.

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - pdevar2polyopvar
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
% DJ, 12/01/2026: Initial coding;

% Check the input
if ~isa(u,'pde_struct')
    error("Input must be a 'pde_var' object.")
end
% A stack [u1;u2;...]: convert each block (free term) as a single state,
% and stack the results in the same order
if numel(u.free)>1
    inputs = {};
    if nargin>=2
        % Convert a pie_struct once, not per block
        if isa(PIE,'pie_struct')
            PIE = npie_struct(PIE);
        end
        inputs = {PIE};
    end
    if nargin>=3
        inputs = {PIE,form};
    end
    x_blocks = cell(numel(u.free),1);
    for i=1:numel(u.free)
        trm = u.free{i}.term;
        if ~isscalar(trm) || ~isscalar(trm{1}) || ~isfield(trm{1},'x')
            error("Input must be a state variable, or a vertical stack of state variables.")
        end
        % is_pde_var checks the rest of the term (no coefficient,
        % derivative, ...) in the recursive call
        u_i = u;
        u_i.x = u.x(trm{1}.x);
        u_i.free = u.free(i);
        u_i.free{1}.term{1}.x = 1;
        x_blocks{i} = pdevar2polyopvar(u_i,inputs{:});
    end
    x = vertcat(x_blocks{:});
    return
end
[logval,obj] = is_pde_var(u);
if ~logval || ~strcmp(obj,'x')
    error("Input must be a state variable, or a vertical stack of state variables.")
end
% Extract the variables and domain
dom = u.dom;
var1 = u.vars(:,1);
% Name the state as the PIE does, if given; else after its ID, unique to
% each state declared with pde_var
if nargin<2
    xname = sprintf('x%d',u.x{1}.ID);
else
    % A linear PIE in the format of a nonlinear one, which names the PDE
    % states (space_pde.x.varname) and has the PIE state PIE.x
    if isa(PIE,'pie_struct')
        PIE = npie_struct(PIE);
    end
    % convert stores the ID of each PDE state in space_pde, and
    % initialize names the PDE states there
    if ~(isa(PIE,'npie_struct') || isa(PIE,'pie_struct')) || ...
            ~all(isfield(PIE.space_pde.x,{'ID','varname'}))
        error("The PIE must be an 'npie_struct' or 'pie_struct' object returned by convert, with the fields PIE.space_pde.x.ID and .varname.")
    end
    idx_pde = find(PIE.space_pde.x.ID==u.x{1}.ID);
    if isempty(idx_pde)
        error("The state is not a PDE state of the PIE.")
    end
    xname = PIE.space_pde.x.varname{idx_pde};
    % The variables and domain of u in the PIE: the output space of the
    % rows of u in T_pde = pie2pde.T (the PDE states of space_pde.x)
    xrow0 = cumsum([0;PIE.space_pde.x.dims(:)]);
    rows_u = xrow0(idx_pde)+1:xrow0(idx_pde+1);
    Top_u = PIE.pie2pde.T(rows_u,:);
    is_var = any(Top_u.depmat.out~=0,1);
    vars_pie = Top_u.vars.out(is_var);
    dom_pie = Top_u.dom.out(is_var,:);
end

% With 'pie': the rows of u of x_pde = T_pde*x+Tw_pde*w+Tu_pde*u, the PDE
% state in terms of the PIE state x and inputs w, u.
if nargin>=3
    if ~strcmpi(form,'pie')
        error("The third input must be 'pie'.")
    end
    % u = T_pde*x only if Tw_pde, Tu_pde are zero in the rows of u (unset
    % if zero for all PDE states)
    Tops_in = {PIE.pie2pde.Tw,PIE.pie2pde.Tu};
    for k=1:numel(Tops_in)
        Top_in = Tops_in{k};
        if size(Top_in,1)>0
            [~,is_zero] = clean_op(Top_in(rows_u,:));
            if ~is_zero
                error("The state depends on the inputs of the PIE (e.g. through its boundary conditions), and cannot be expressed in terms of the PIE state alone.")
            end
        end
    end
    x_pie = Top_u*PIE.x;
end

% Declare the polyopvar output, with the same vector size as the state
if isempty(var1)
    x = polyopvar(xname,u.size);
else
    x = polyopvar(xname,u.size,var1,dom);
end

% With PIE, declare u on its variables in the PIE, which convert may merge
% and rescale (e.g. to [-1,1] for delays), so that x matches the PIE
if nargin>=2
    % (:): an ODE state has empty vars, dom of either orientation
    is_own_vars = isequal(vars_pie(:),x.vars.in(:)) && ...
        isequal(dom_pie(:),x.dom.in(:));
    if ~is_own_vars
        warning('pdevar2polyopvar:rescaledVars',"convert has merged or rescaled the spatial variables of the state: it is returned in the variables of the PIE, (%s) on %s, not in its own, (%s) on %s.", ...
            strjoin(vars_pie,','),mat2str(dom_pie),strjoin(x.vars.in,','),mat2str(x.dom.in))
        x = polyopvar(xname,u.size,vars_pie,dom_pie);
    end
end
if nargin>=3
    x = x_pie;
end

end
