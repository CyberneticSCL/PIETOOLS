function [PIE,var_map] = rescalePIE(PIE,dom_new,flag)
% [PIE_NEW,VAR_MAP] = RESCALEPIE(PIE,DOM_NEW) poses the PIE on the box
% DOM_NEW, by the change of variables s_k = offset_k + scale_k*sbar_k
% that maps DOM_NEW onto PIE.dom. Every function x of the
% spatial variables (a state, input or output) is replaced by
%
%       xbar(sbar) = (V*x)(sbar) := x(offset + scale*sbar),
%
% V the identity on R^n, and every operator X of the PIE by V*X*inv(V),
% by the scale_op method of its class: in its kernels s_k becomes
% offset_k + scale_k*sbar_k, with a factor |scale_k| for each integral
% along s_k. Then x solves PIE if and only if V*x solves PIE_NEW, with the
% same finite-dimensional inputs and outputs. V maps a product of
% functions to the product of their images, so that the polynomial
% operators of a nonlinear PIE map in the same way.
% RESCALEPIE(PIE,DOM_NEW,'verbose'), or RESCALEPIE(PIE,'verbose') on
% [-1,1], also prints the substitutions.
%
% INPUT
% - PIE:        'pie_struct' or 'npie_struct' object;
% - dom_new:    (optional) nv x 2 array, row k the new interval [c,d] of
%               the variable PIE.space.vars{k}, or 1 x 2 array, the
%               interval of every variable. The lower
%               limit of the current interval maps to c and the upper to
%               d, so that d<c reverses the variable. Defaults to [-1,1],
%               also when empty;
% - flag:       (optional) char or cellstr of options. With 'verbose', the
%               substitution s_k --> offset_k + scale_k*s_k and the new
%               interval of each rescaled variable are printed. May also be
%               the second input, with DOM_NEW then [-1,1]. Defaults to
%               none (nothing printed);
%
% OUTPUT
% - PIE_NEW:    object of the class of PIE, on DOM_NEW: its operators,
%               PIE.space.dom, the maps PIE.pie2pde and PIE.pde2pie, and
%               the domains in PIE.space_pde of the variables that are also
%               variables of PIE.space;
% - var_map:    struct with fields
%       vars:   1 x nv cellstr, the spatial variables PIE.space.vars;
%       dom:    nv x 2 array, the domain of PIE;
%    dom_new:   nv x 2 array, the domain of PIE_NEW;
%     offset:   nv x 1 array, offset_k;
%      scale:   nv x 1 array, scale_k, with s_k = offset_k+scale_k*sbar_k;
%
% NOTES
% - V does not preserve norms: for x depending on the variables s_k with
%   k in S, ||V*x|| = prod_{k in S} |scale_k|^(-1/2) ||x||. Stability, and
%   the maps between finite-dimensional inputs and outputs, are unchanged;
%   an L2-gain with a distributed input or output is not.
% - PIE_NEW describes the PDE in the variables sbar. PIE.pie2pde returns
%   the PDE state as a function of sbar, and each derivative of order n
%   in s_k in PIE.pde2pie gains the factor scale_k^(-n) (chain rule, of
%   sign (-1)^n for a reversed variable), applied in the field C. A
%   reversed variable also exchanges the lower and upper boundary in the
%   field loc.

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - rescalePIE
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
% DJ, 12/10/2026: Initial coding;


% % % Check the inputs, and set up the change of variables.
if ~isa(PIE,'pie_struct') && ~isa(PIE,'npie_struct')
    error("The PIE must be a 'pie_struct' or 'npie_struct' object.")
end
if nargin==2 && (ischar(dom_new) || isstring(dom_new) || iscell(dom_new))
    % RESCALEPIE(PIE,FLAG): options, on the default domain
    flag = dom_new;
    dom_new = [-1,1];
elseif nargin<2
    dom_new = [-1,1];
end
if ~exist('flag','var') || isempty(flag)
    flag = {};
end
flag = cellstr(flag);
if ~all(ismember(flag,{'verbose'}))
    error("The only option supported is 'verbose'.")
end
if ~PIE.is_initialized
    PIE = initialize(PIE);
end
vnames = reshape(PIE.space.vars,1,[]);
nvars = numel(vnames);
dom = PIE.space.dom;
% s = offset + scale*sbar maps dom_new onto dom
var_map = get_var_map(vnames,dom,dom_new);
dom_new = var_map.dom_new;
if all(var_map.offset==0 & var_map.scale==1)
    return
end


% % % Map the operators of the PIE, and the maps between PDE and PIE, which
% % % are in the variables of the PIE.
op_names = intersect({'T','Tw','Tu','A','f','Bw','Bu','Cz','gz','Dzw','Dzu',...
                      'Cy','gy','Dyw','Dyu','K','Kw','Ku'},properties(PIE));
for k=1:numel(op_names)
    PIE.(op_names{k}) = map_op(PIE.(op_names{k}),var_map,[]);
end
for fname = fieldnames(PIE.pie2pde)'
    PIE.pie2pde.(fname{1}) = map_op(PIE.pie2pde.(fname{1}),var_map,[]);
end
% Component i of the PIE is C applied to derivatives of order diff(i,k) in
% s_k, evaluated at loc(i,k), and d/ds_k = scale_k^(-1) d/dsbar_k:
% column-block i of C gets the factor prod_k scale_k^(-diff(i,k)).
is_rev = reshape(var_map.scale<0,1,[]);
for obj = {'x','w','u'}
    p2p = PIE.pde2pie.(obj{1});
    % A reversed variable swaps its lower (-1) and upper (1) boundary
    if any(is_rev) && isfield(p2p,'loc') && ~isempty(p2p.loc)
        if size(p2p.loc,2)~=nvars
            error("PIE.pde2pie.%s.loc must have a column for each spatial variable of the PIE.",obj{1})
        end
        PIE.pde2pie.(obj{1}).loc(:,is_rev) = -p2p.loc(:,is_rev);
    end
    if ~isfield(p2p,'C') || ~isfield(p2p,'diff') || isempty(p2p.diff)
        continue
    elseif size(p2p.diff,2)~=nvars
        error("PIE.pde2pie.%s.diff must have a column for each spatial variable of the PIE.",obj{1})
    end
    blk_fac = prod(var_map.scale(:)'.^(-p2p.diff),2);
    if ~isa(p2p.C,'opvar') && ~isa(p2p.C,'tensopmat') && any(blk_fac~=1)
        % An unset C (the identity) has no blocks to carry the factors
        error("PIE.pde2pie.%s.C must be set when a component involves derivatives along a variable that is rescaled.",obj{1})
    end
    PIE.pde2pie.(obj{1}).C = map_op(p2p.C,var_map,blk_fac);
end


% % % Set the new domain, also of the variables of the PDE that are those
% % % of the PIE, on the same interval.
PIE.space.dom = dom_new;
vars_pde = PIE.space_pde.vars;
dom_pde = PIE.space_pde.dom;
if size(dom_pde,1)==numel(vars_pde)
    [is_same,idcs] = ismember(vars_pde(:),vnames);
    is_same(is_same) = all(dom_pde(is_same,:)==dom(idcs(is_same),:),2);
    dom_pde(is_same,:) = dom_new(idcs(is_same),:);
    PIE.space_pde.dom = dom_pde;
end
PIE = initialize(PIE);


% % % List the substitution s_k --> offset_k + scale_k*s_k, and the new
% % % interval, of each rescaled variable, in aligned columns
if ismember('verbose',flag)
    idcs_mapped = find(var_map.offset~=0 | var_map.scale~=1)';
    names = cellfun(@varname2display,vnames(idcs_mapped),'UniformOutput',false);
    subs = cell(size(names));
    sgn = {' + ',' - '};
    for j=1:numel(idcs_mapped)
        k = idcs_mapped(j);
        % Leave out an offset 0 and a factor 1; a negative scale (reversed
        % variable) as a minus sign
        subs{j} = names{j};
        if abs(var_map.scale(k))~=1
            subs{j} = [num2str(abs(var_map.scale(k))),'*',subs{j}];
        end
        if var_map.offset(k)~=0
            subs{j} = [num2str(var_map.offset(k)),sgn{1+(var_map.scale(k)<0)},subs{j}];
        elseif var_map.scale(k)<0
            subs{j} = ['-',subs{j}];
        end
        subs{j} = [subs{j},','];
    end
    % One line per variable: name, substitution, new interval, in columns
    % of the widths of the longest name and substitution
    fprintf('\nThe following spatial variables have been rescaled to exist on a new domain, substituting in the PIE:\n');
    len_name = max(cellfun(@numel,names));      len_sub = max(cellfun(@numel,subs));
    for j=1:numel(idcs_mapped)
        k = idcs_mapped(j);
        fprintf('  %-*s  -->  %-*s  %s \x2208 [%s,%s]\n',len_name,names{j},len_sub,subs{j},...
                names{j},num2str(dom_new(k,1)),num2str(dom_new(k,2)));
    end
end

end
% % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % %



%% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %% %%
function P = map_op(P,var_map,blk_fac)
% P = MAP_OP(P,VAR_MAP,BLK_FAC) returns V*P*inv(V), V the change of
% variables VAR_MAP, by the method scale_op of the class of P, with
% column-block j multiplied by BLK_FAC(j).
%
% INPUT
% - P:       'opvar', 'tensopmat', 'polyopvar', 'tensopvar', 'sopvar' or
%            'intop' object, or a 'double' array (returned as is); an
%            empty cell is returned as is;
% - var_map: struct with fields vars, dom, dom_new, offset, scale (as in
%            the OUTPUT of RESCALEPIE), for the variables of the PIE;
% - blk_fac: [] (no factor), or an array with a factor per column-block
%            of an 'opvar' or 'tensopmat' object;
%
% OUTPUT
% - P:       object of the same class, on the new domain.
if isa(P,'opvar') || isa(P,'tensopmat') || isa(P,'polyopvar') || ...
        isa(P,'tensopvar') || isa(P,'sopvar') || isa(P,'intop')
    P = scale_op(P,var_map);
elseif ~isa(P,'double') && ~(iscell(P) && isempty(P))
    error("Operators of class '%s' are not supported.",class(P))
end
if isempty(blk_fac) || all(blk_fac==1)
    return
end
% Multiply column-block j by blk_fac(j), after scale_op (which is linear)
if isa(P,'opvar')
    blks = P.C;
else
    blks = P.ops;
end
% One factor per column-block
if numel(blk_fac)~=size(blks,2)
    error("PIE.pde2pie.(x,w,u).C must have a column-block for each component.")
end
for k=1:numel(blks)
    [~,j] = ind2sub(size(blks),k);
    if blk_fac(j)~=1
        blks{k} = blk_fac(j)*blks{k};
    end
end
% Rebuild the object from the scaled blocks
if isa(P,'opvar')
    P = opvar(blks,metadata(P));
else
    P.ops = blks;
    P = initialize(P);
end
end
% % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % %
