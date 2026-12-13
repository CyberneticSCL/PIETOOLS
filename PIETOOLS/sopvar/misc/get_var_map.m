function var_map = get_var_map(vars,dom,varargin)
% VAR_MAP = GET_VAR_MAP(VARS,DOM,...) returns the change of variables
%
%       s_k = offset_k + scale_k*sbar_k
%
% of each spatial variable VARS{k}, on its current interval DOM(k,:), that
% maps its new interval onto the current one. Posing an operator or a PIE
% on the new domain replaces each function u of s by
% (V*u)(sbar) = u(offset + scale*sbar). The remaining inputs select the
% variables and their new intervals:
%
%   GET_VAR_MAP(VARS,DOM)               every variable on [-1,1];
%   GET_VAR_MAP(VARS,DOM,DOM_NEW)       variable VARS{k} on DOM_NEW(k,:);
%   GET_VAR_MAP(VARS,DOM,SEL)           the variables SEL on [-1,1];
%   GET_VAR_MAP(VARS,DOM,SEL,DOM_NEW)   variable SEL{k} on DOM_NEW(k,:);
%   GET_VAR_MAP(VARS,DOM,VAR_MAP_IN)    the change of variables VAR_MAP_IN.
%
% The other variables get offset 0 and scale 1; names in SEL or in
% VAR_MAP_IN.vars that are not in VARS are ignored.
%
% INPUT
% - vars:       char, or cellstr of nv distinct names, the spatial
%               variables;
% - dom:        nv x 2 array, row k the current interval [a_k,b_k]
%               (a_k<b_k) of variable vars{k};
% - sel:        (optional) char, string, cellstr, or 'polynomial' array of
%               pvars, the names of the ns variables to rescale;
% - dom_new:    (optional) ns x 2 array, row k the new interval [c,d] of
%               variable sel{k} (of vars{k} without SEL), or 1 x 2 array,
%               the new interval of every variable. The lower limit a_k
%               maps to c and the upper limit b_k to d, so that d<c
%               reverses the direction of the variable (c~=d). Defaults to
%               [-1,1], also when empty;
% - var_map_in: (optional) struct with the fields of VAR_MAP (vars,
%               offset, scale; dom, dom_new optional), to apply that map:
%               each variable in VAR_MAP_IN.vars gets its offset and
%               scale. Its fields dom and dom_new, if present, must agree
%               with DOM and with offset, scale, and dom_new is then used
%               as is, so that a map is applied exactly as before;
%
% OUTPUT
% - var_map:    struct with fields
%       vars:   1 x nv cellstr, the variables, which keep their names
%               (those of both s_k and sbar_k);
%       dom:    nv x 2 array, the interval of s_k;
%    dom_new:   nv x 2 array, the interval of sbar_k, sorted;
%     offset:   nv x 1 array, offset_k;
%      scale:   nv x 1 array, scale_k, negative for a reversed variable.
%
% NOTES
% - The inverse map is sbar_k = (s_k - offset_k)/scale_k.
% - A variable whose new interval is its current one gets offset 0 and
%   scale 1, exactly.
%
% For support, contact M. Peet, Arizona State University at mpeet@asu.edu

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - get_var_map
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
% DJ, 12/10/2026: Initial coding;

% % % Check the variables and their current intervals
if ischar(vars) || isstring(vars)
    vars = cellstr(vars);
elseif ~iscellstr(vars)
    error("The variables must be specified as a cellstr of names.")
end
vars = reshape(vars,1,[]);
nvars = numel(vars);
if numel(unique(vars))~=nvars
    error("Variable names must be unique.")
end
% The current intervals: a real nv x 2 array, 0 x 2 without variables
if nvars==0 && isempty(dom)
    dom = zeros(0,2);
end
if ~isnumeric(dom) || ~isreal(dom) || ~isequal(size(dom),[nvars,2])
    error("The current domain must be a %d x 2 array, with a row for each variable.",nvars)
end
dom = double(dom);
% At most two inputs after VARS and DOM
if nargin>4
    error("Too many input arguments.")
end


% % % A given change of variables
if nargin==3 && isstruct(varargin{1})
    var_map = apply_map(vars,dom,varargin{1});
    return
end


% % % New intervals of the variables SEL, by default all of VARS
if nargin==4 || (nargin==3 && ~isnumeric(varargin{1}))
    sel = get_names(varargin{1});
    dom_new = [];
    if nargin==4
        dom_new = varargin{2};
    end
else
    sel = vars;
    dom_new = [];
    if nargin==3
        dom_new = varargin{1};
    end
end
% The new intervals: [-1,1] if none are given; a single row for all
% variables of SEL, or one row each
nsel = numel(sel);
if isnumeric(dom_new) && isempty(dom_new)
    dom_new = [-1,1];
end
if ~isnumeric(dom_new) || ~isreal(dom_new) || size(dom_new,2)~=2 ...
        || ~any(size(dom_new,1)==[1,nsel])
    error("The new domain must be a 1 x 2 or %d x 2 array of intervals [c,d].",nsel)
end
dom_new = double(dom_new);
if size(dom_new,1)==1
    dom_new = repmat(dom_new,nsel,1);
end
% The variables of VARS among SEL
[is_var,idcs] = ismember(sel,vars);
idcs = idcs(is_var);
dom_old = dom(idcs,:);          dom_new = dom_new(is_var,:);
if any(~isfinite(dom_old(:))) || any(dom_old(:,1)>=dom_old(:,2))
    error("A variable can only be rescaled to a new interval if its domain is a finite interval.")
end
if any(~isfinite(dom_new(:))) || any(dom_new(:,1)==dom_new(:,2))
    error("Each new interval must be a finite interval [c,d] with c~=d.")
end
% offset + scale*c = a_k and offset + scale*d = b_k, with scale<0 if d<c
scale = (dom_old(:,2)-dom_old(:,1))./(dom_new(:,2)-dom_new(:,1));
offset = dom_old(:,1) - scale.*dom_new(:,1);
var_map = fill_map(vars,dom,idcs,offset,scale,sort(dom_new,2));

end
% % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % %



%% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %%
function var_map = apply_map(vars,dom,map_in)
% VAR_MAP = APPLY_MAP(VARS,DOM,MAP_IN) checks the change of variables
% MAP_IN and returns it for the variables VARS on the intervals DOM.
%
% INPUTS
% - vars:   1 x nv cellstr, the variables;
% - dom:    nv x 2 array, their current intervals;
% - map_in: struct with fields vars, offset, scale, and optionally dom,
%           dom_new, as VAR_MAP;
%
% OUTPUTS
% - var_map: struct as returned by GET_VAR_MAP.
if ~isscalar(map_in) || ~all(isfield(map_in,{'vars','offset','scale'}))
    error("A change of variables must be specified as a struct with fields 'vars', 'offset' and 'scale', as the output var_map.")
end
% The variables of the map: distinct names
vars_in = map_in.vars;
if ischar(vars_in) || isstring(vars_in)
    vars_in = cellstr(vars_in);
end
if ~iscellstr(vars_in) || numel(unique(vars_in))~=numel(vars_in)
    error("The field 'vars' of the change of variables must be a cellstr of distinct names.")
end
% Offset and scale: a real, finite element per variable, scale nonzero
nin = numel(vars_in);
offset_in = map_in.offset(:);       scale_in = map_in.scale(:);
if ~isnumeric(offset_in) || ~isnumeric(scale_in) || ~isreal(offset_in) || ~isreal(scale_in) ...
        || numel(offset_in)~=nin || numel(scale_in)~=nin || any(~isfinite([offset_in;scale_in])) || any(scale_in==0)
    error("The fields 'offset' and 'scale' of the change of variables must be real arrays with an element for each variable, scale nonzero.")
end
% The variables of VARS in the map, at positions pos of VARS and idcs of
% the map
[is_map,idcs] = ismember(vars,vars_in);
pos = find(is_map);     idcs = idcs(is_map);
dom_old = dom(pos,:);
if any(~isfinite(dom_old(:))) || any(dom_old(:,1)>=dom_old(:,2))
    error("A variable can only be rescaled to a new interval if its domain is a finite interval.")
end
offset = double(reshape(offset_in(idcs),[],1));
scale = double(reshape(scale_in(idcs),[],1));
% sbar = (s-offset)/scale. A map built for other intervals, or with a new
% interval that offset, scale do not give, is refused.
dom_new = sort([(dom_old(:,1)-offset)./scale,(dom_old(:,2)-offset)./scale],2);
dom_ref = struct('dom',dom_old,'dom_new',dom_new);
for fname = intersect({'dom','dom_new'},fieldnames(map_in))'
    dom_given = map_in.(fname{1});
    if ~isnumeric(dom_given) || ~isequal(size(dom_given),[nin,2])
        error("The field '%s' of the change of variables must be a %d x 2 array.",fname{1},nin)
    end
    dom_given = dom_given(idcs,:);
    k = find(any(abs(dom_given-dom_ref.(fname{1}))>1e-12*max(1,abs(dom_ref.(fname{1}))),2),1);
    if ~isempty(k)
        error("The field '%s' of the change of variables gives variable %s the interval [%g,%g], where the current interval and offset, scale give [%g,%g].",...
              fname{1},vars_in{idcs(k)},dom_given(k,1),dom_given(k,2),dom_ref.(fname{1})(k,1),dom_ref.(fname{1})(k,2))
    end
end
% A new interval given in the map is used as is
if isfield(map_in,'dom_new')
    dom_new = map_in.dom_new(idcs,:);
end
var_map = fill_map(vars,dom,pos,offset,scale,dom_new);
end
% % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % %



%% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %%
function var_map = fill_map(vars,dom,pos,offset,scale,dom_new)
% VAR_MAP = FILL_MAP(VARS,DOM,POS,OFFSET,SCALE,DOM_NEW) returns VAR_MAP for
% the variables VARS on the intervals DOM, with offset, scale and new
% interval those given for the variables at positions POS of VARS, and
% offset 0, scale 1 and the current interval for the others.
%
% INPUTS
% - vars:   1 x nv cellstr, the variables;
% - dom:    nv x 2 array, their current intervals;
% - pos:    array of n distinct indices in 1:nv;
% - offset, scale: n x 1 arrays;
% - dom_new: n x 2 array, the new intervals, sorted;
%
% OUTPUTS
% - var_map: struct as returned by GET_VAR_MAP.
nvars = numel(vars);
var_map = struct('vars',{vars},'dom',dom,'dom_new',dom,...
                 'offset',zeros(nvars,1),'scale',ones(nvars,1));
var_map.offset(pos) = offset;
var_map.scale(pos) = scale;
var_map.dom_new(pos,:) = dom_new;
end
% % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % %



%% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %%
function names = get_names(sel)
% NAMES = GET_NAMES(SEL) returns the names of the variables SEL as a
% column cellstr, an error if they are not distinct.
%
% INPUTS
% - sel:    char, string, cellstr, or 'polynomial' array of pvars, kept
%           in the order of its elements (the field varname of a
%           'polynomial' array is sorted);
%
% OUTPUTS
% - names:  n x 1 cellstr.

% The name of each element of SEL
if ischar(sel) || isstring(sel)
    names = cellstr(sel);
elseif isa(sel,'polynomial')
    names = cell(numel(sel),1);
    for k=1:numel(sel)
        pvar_k = sel(k);
        if ~ispvar(pvar_k)
            error("Variables must be specified as char, cellstr, or 'polynomial' array of pvars.")
        end
        names(k) = pvar_k.varname;
    end
elseif iscellstr(sel)
    names = sel;
else
    error("Variables must be specified as char, cellstr, or 'polynomial' array of pvars.")
end
% A column of distinct names
names = names(:);
if numel(unique(names))~=numel(names)
    error("Variable names must be unique.")
end
end
% % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % %
