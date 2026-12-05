function PIE_out = pie2npie_struct(PIE_in)
% PIE_OUT = PIE2NPIE_STRUCT(PIE_IN) takes a linear PIE in 'pie_struct'
% format and returns an 'npie_struct' object representing the same PIE,
% with the right-hand sides of the PIE expressed as (linear) distributed
% polynomials.
%
% INPUTS
% - PIE_in:     'pie_struct' object representing a linear PIE in any
%               number of spatial variables, with the operators as
%               'opvar' objects (it is initialized if it is not yet);
%
% OUTPUTS
% - PIE_out:    'npie_struct' representing the same PIE as the input,
%                   d/dt (T*x+Tw*w+Tu*u) = f(x) + Bw*w + Bu*u,
%                                     z = gz(x) + Dzw*w + Dzu*u,
%                                     y = gy(x) + Dyw*w + Dyu*u,
%                   Ku*u + Kw*w + K*x = 0,
%               with the polynomials f = A*x, gz = Cz*x, gy = Cy*x, as
%               'polyopvar' objects, and the operators T, ..., Ku as
%               'tensopmat' objects. The components of the state x, the
%               inputs, and the outputs are those of PIE_in.space, with the
%               state components named 'x1_pie', ... (numbers zero-padded
%               to a common width). The
%               function spaces and maps between the PDE and the PIE
%               (space_pde, pie2pde, pde2pie) and PIE_in.misc are copied;
%

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - pie2npie_struct
%
% Copyright (C)2026  PIETOOLS Team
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
% DJ, 10/15/2026: Initial coding;


% Initialize the PIE if needed
if ~PIE_in.is_initialized
    PIE_in = initialize(PIE_in);
end
obj_types = {'x','w','u','y','z'};
vnames = PIE_in.space.vars;     
space_pde = PIE_in.space_pde;

% Declare the function spaces, naming the state components using zero-
% padded numbers, so that the names are sorted in the order of the
% components.
PIE_out = npie_struct();
PIE_out.space.vars = vnames;        
PIE_out.space.dom = PIE_in.space.dom;
for obj = obj_types
    PIE_out.space.(obj{1}).dims = PIE_in.space.(obj{1}).dims;
    PIE_out.space.(obj{1}).depmat = PIE_in.space.(obj{1}).depmat;
end
ncomps = numel(PIE_in.space.x.dims);
PIE_out.space.x.varname = arrayfun(@(i) sprintf(['x%0',num2str(numel(num2str(ncomps))),'d_pie'],i),(1:ncomps)','UniformOutput',false);
PIE_out.space_pde.vars = space_pde.vars;      
PIE_out.space_pde.dom = space_pde.dom;
for obj = obj_types
    for f = {'dims','depmat','ID'}
        PIE_out.space_pde.(obj{1}).(f{1}) = space_pde.(obj{1}).(f{1});
    end
end

% Describe the components of each type of space by their sizes (dims) and
% the variables they depend on (depmat), to match them with the spaces of
% the operators.
space_pie = PIE_in.space;      
space_pie.k = struct('dims',[],'depmat',[]);
% The outputs 'p' of T, Tw, Tu (and inputs of pie2pde.X) are x, except in a
% PIE without dynamics (A, ..., Dyu zero, e.g. a BVP), where they are the
% PDE state, which may lack auxiliary components of x.
is_zero = @(P) all(cellfun(@(B) isempty(B) || (isa(B,'sopvar') && ~any(cellfun(@nnz,B.params(:)))),P.C(:)));
is_BVP = all(cellfun(@(n) is_zero(PIE_in.(n)),{'A','Bw','Bu','Cz','Dzw','Dzu','Cy','Dyw','Dyu'}));
space_pie.p = space_pie.x;
if is_BVP
    space_pie.p = space_pie.k;
end
cop_convert = @(P,so,vo,si,vi) opvar2tensopmat(P,struct('out',so.dims,'in',si.dims),...
        struct('out',{vo},'in',{vi}),struct('out',so.depmat,'in',si.depmat));

% Convert the operators to 'tensopmat' objects
ops = {'T','T','p','x';     'Tw','Tw','p','w';      'Tu','Tu','p','u';
       'Bw','Bw','x','w';   'Bu','Bu','x','u';      'Dzw','Dzw','z','w';
       'Dzu','Dzu','z','u'; 'Dyw','Dyw','y','w';    'Dyu','Dyu','y','u';
       'K','K','k','x';      'Kw','Kw','k','w';      'Ku','Ku','k','u'};
% Without dynamics, the zero B and D operators stay unset
if is_BVP
    ops = ops([1:3,10:12],:);
end
for k=1:size(ops,1)
    P = PIE_in.(ops{k,2});
    if size(P,1)>0 && size(P,2)>0
        PIE_out.(ops{k,1}) = cop_convert(P,space_pie.(ops{k,3}),vnames,space_pie.(ops{k,4}),vnames);
    end
end
% Without dynamics, K must be set to mark the PIE as such
if is_BVP && size(PIE_in.K,1)==0
    used = any(space_pie.x.depmat,1);
    [vars_x,idx] = sort(reshape(vnames(used),1,[]));
    dom_x = PIE_in.space.dom(used,:);    depmat_x = double(space_pie.x.depmat(:,used));
    PIE_out.K = mat2tensopmat(sparse(0,sum(space_pie.x.dims)),struct('out',zeros(0,1),'in',space_pie.x.dims),...
        struct('out',{cell(1,0)},'in',{vars_x}),struct('out',zeros(0,2),'in',dom_x(idx,:)),struct('out',zeros(0,0),'in',depmat_x(:,idx)));
end
% Convert A, Cz, and Cy to polynomials in the state; without dynamics,
% f, gz, gy stay unset.
x = PIE_out.x;
polys = {'f','A','x';   'gz','Cz','z';  'gy','Cy','y'};
if is_BVP
    polys = cell(0,3);
end
for k=1:size(polys,1)
    P = PIE_in.(polys{k,2});
    if size(P,1)>0 && size(P,2)>0
        PIE_out.(polys{k,1}) = cop_convert(P,space_pie.(polys{k,3}),vnames,space_pie.x,vnames)*x;
    end
end

% Copy the maps between the PDE and the PIE, converting the operators; a
% map without rows or columns (e.g. pie2pde.Tw without inputs) keeps its
% empty default.
for obj = obj_types
    p2p = PIE_in.pde2pie.(obj{1});
    for f = setdiff(fieldnames(p2p)','C','stable')
        PIE_out.pde2pie.(obj{1}).(f{1}) = p2p.(f{1});
    end
    if isfield(p2p,'C') && isa(p2p.C,'opvar') && all(size(p2p.C)>0)
        PIE_out.pde2pie.(obj{1}).C = cop_convert(p2p.C,space_pie.(obj{1}),vnames,space_pie.k,[]);
    end
end
% The maps from PIE to PDE: field of pie2pde, type of its rows (in
% space_pde) and of its columns (in space_pie; for X the rows 'p' of T).
% The rows, one space of the grid per PDE component, are taken from the
% grid: the map is in the variables of the PIE, which may be renamed from
% space_pde.vars (e.g. s -> s1 with delays).
p2p_maps = {'X','x','p'; 'T','x','x'; 'Tw','x','w'; 'Tu','x','u';
            'W','w','w'; 'U','u','u'; 'Y','y','y'; 'Z','z','z'};
for m = 1:size(p2p_maps,1)
    [fname,~,col_ty] = p2p_maps{m,:};
    if isfield(PIE_in.pie2pde,fname) && isa(PIE_in.pie2pde.(fname),'opvar') && all(size(PIE_in.pie2pde.(fname))>0)
        PIE_out.pie2pde.(fname) = cop_convert(PIE_in.pie2pde.(fname),space_pie.k,[],space_pie.(col_ty),vnames);
    end
end
PIE_out.misc = PIE_in.misc;
PIE_out = initialize(PIE_out);

end
% % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % %
