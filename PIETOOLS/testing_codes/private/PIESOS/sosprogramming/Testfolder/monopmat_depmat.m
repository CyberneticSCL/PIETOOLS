function Zop = monopmat_depmat(dims,vars,dom,depmat,degs,opts)
% ZOP = MONOPMAT_DEPMAT(DIMS,VARS,DOM,DEPMAT,DEGS,OPTS) returns, for the
% tests, the basis operator of the function space DIMS, VARS, DOM, DEPMAT,
% the input of monopmat before 11/25/2026: by monopmat_old, a copy of the
% earlier monopmat kept in the development copy of PIESOS only, if it is
% on the path (a reference independent of monopmat); else by monopmat on
% the basis of the space (space2basis), as piesos_quadopvar and
% piesos_lpivar build it.
%
% INPUTS
% - dims, vars, dom, depmat, degs, opts: the inputs of the earlier
%           monopmat, with depmat.out the same for every block (and,
%           without monopmat_old, vars.in sorted and each used by a state);
%
% OUTPUTS
% - Zop:    'tensopmat' object, the basis operator;
%
% DJ (CC), 11/28/2026: Initial coding;
% DJ (CC), 11/28/2026: depmat2basis takes a basis as struct: the space as
%                        such a struct (space2struct), and opts.out;
% DJ (CC), 11/28/2026: PIETOOLS: monopmat takes only a 'polyopvar' basis:
%                        the space as a basis (space2basis);

if nargin<5
    degs = 0;
end
if nargin<6
    opts = struct();
end
if exist('monopmat_old','file')==2
    Zop = monopmat_old(dims,vars,dom,depmat,degs,opts);
    return
end
% Every block maps to the same output variables
dep_out = logical(depmat.out);
if any(any(dep_out~=dep_out(1,:)))
    error('monopmat_depmat: without monopmat_old, depmat.out must be the same for every block.')
end
[~,Z] = space2basis(dims,vars,dom,depmat);     % the fields 'in'
is_out = dep_out(1,:);
opts.out = struct('vars',{vars.out(is_out)},'dom',dom.out(is_out,:));
% degs.out over all of vars.out: keep the columns of opts.out, per block
if isnumeric(degs) || iscell(degs)
    degs = struct('in',{degs},'out',{degs});
end
q = numel(dims);
D = degs.out;
if ~(iscell(D) && numel(D)==q)
    if ~(iscell(D) && isscalar(D))
        D = {D};
    end
    D = repmat(D,1,q);
end
for j=1:q
    if ~all(is_out) && size(D{j},2)==numel(vars.out)
        D{j} = D{j}(:,is_out);
    end
end
degs.out = D;
Zop = monopmat(Z,degs,opts);
end
