function Test_piesos_lpivar()
% TEST_PIESOS_LPIVAR tests, using assertions, piesos_lpivar,
%   [prog,Pop,Pmat,Zop] = piesos_lpivar(prog,Z,out,degs,opts),
% which declares the indefinite operator variable Pop = Pmat*Zop, returned
% as a struct with fields P=Pmat and Z=Zop. Most cases give the function
% spaces of the earlier input form (dims, vars, dom, depmat with fields in
% and out) as a struct Z and an output struct, by lpivar_space.
%
% Ground truths are independent of the function under test:
%  - monomial counts, by hand: for a state and output on one variable s,
%    the 3-PI operator has a multiplier term (kernel in s) and a lower and
%    an upper integral term (kernels in s and the dummy variable). With
%    maximal degree d per variable these have d+1, (d+1)^2 and (d+1)^2
%    monomials, so Zop has 3 rows for d=0 and 2+4+4=10 for d=1; excluding
%    the integral terms leaves the d+1 monomials of the multiplier;
%  - decision variables: Pmat has one decision variable for each of its
%    entries, and as many columns as Zop has rows, one block row per
%    output;
%  - the blocks of Zop of an output are those of monopmat, with the output
%    dependence of that output (stacked over the outputs);
%  - errors.

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - Test_piesos_lpivar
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
% DJ (CC), 10/15/2026: Initial coding;
% DJ (CC), 11/25/2026: case_blocks_match_monopmat: reference monopmat_old
%                        (monopmat now takes a basis Z);
% DJ (CC), 11/26/2026: A basis Z and an output space as input:
%                        case_basis_form (as the function spaces),
%                        case_basis_mixed (x1(s1) o x2(s1,s2));
% DJ (CC), 11/28/2026: The reference by monopmat_depmat: monopmat_old if
%                        on the path, else depmat2basis and monopmat
%                        (PIETOOLS, which has no monopmat_old);
% DJ (CC), 11/28/2026: piesos_lpivar takes only a basis Z (polyopvar or
%                        struct) and an output space: the calls of the
%                        earlier form renamed lpivar_space (same arguments,
%                        converted by space2struct); case_basis_form then
%                        compares the struct with the polyopvar basis;
% DJ (CC), 11/28/2026: PIETOOLS: piesos_lpivar takes only a 'polyopvar'
%                        basis: the space as a basis by space2basis;

tests = {@case_scalar_counts, @case_defaults, @case_vector_output, @case_blocks_match_monopmat, ...
         @case_exclude, @case_functional, @case_errors, ...
         @case_basis_form, @case_basis_mixed};                              % DJ (CC), 11/26/2026
nfail = 0;
for i=1:numel(tests)
    try
        tests{i}();
        fprintf('PASS  %s\n',func2str(tests{i}));
    catch err
        nfail = nfail+1;
        fprintf('FAIL  %s\n      %s\n',func2str(tests{i}),err.message);
        for k=1:min(3,numel(err.stack))
            fprintf('        in %s, line %d\n',err.stack(k).name,err.stack(k).line);
        end
    end
end
if nfail>0
    error('Test_piesos_lpivar: %d of %d cases failed.',nfail,numel(tests));
end
fprintf('Test_piesos_lpivar: all %d cases passed.\n',numel(tests));
end


%% ---- helpers ----------------------------------------------------------
function [prog,dims,vars,dom,depmat] = setup(dimout,depout)
x1 = polyopvar('x1',polynomial({'s'}),[0,1]);
prog = piesos_program(x1);
dims = struct('in',1,'out',dimout);
vars = struct('in',{{'s'}},'out',{{'s'}});
dom = struct('in',[0 1],'out',[0 1]);
depmat = struct('in',1,'out',depout);
end

function assert_err(f,needle)
try
    f();
catch err
    assert(contains(err.message,needle),'Wrong error message: "%s".',err.message);
    return
end
error('Expected an error containing "%s", none thrown.',needle);
end

function varargout = lpivar_space(prog,dims,vars,dom,depmat,varargin)
% [PROG,POP,PMAT,ZOP] = LPIVAR_SPACE(PROG,DIMS,VARS,DOM,DEPMAT,DEGS,OPTS)
% calls piesos_lpivar with the function spaces of its earlier input form
% (before 11/28/2026): the fields 'in' as a basis (space2basis), the
% fields 'out' as the output space (DJ (CC), 11/28/2026).
%
% INPUTS
% - prog, degs, opts: as piesos_lpivar;
% - dims, vars, dom, depmat: structs with fields 'in' and 'out';
%
% OUTPUTS: those of piesos_lpivar
[~,S] = space2basis(dims,vars,dom,depmat);     % the input space (in)
out = struct('dims',dims.out,'vars',{vars.out},'dom',dom.out,'depmat',depmat.out);
[varargout{1:max(1,nargout)}] = piesos_lpivar(prog,S,out,varargin{:});
end

function nr = nrows(Zop)
nr = size(Zop,1);
end


%% ---- cases ------------------------------------------------------------
function case_scalar_counts()
[prog,dims,vars,dom,depmat] = setup(1,true);
for d=0:2
    n0 = numel(prog.decvartable);
    [prog1,Pop,Pmat,Zop] = lpivar_space(prog,dims,vars,dom,depmat,d);       % DJ (CC), 11/28/2026
    nZ = (d+1) + 2*(d+1)^2;
    assert(nrows(Zop)==nZ,'d=%d: expected %d rows of Zop, got %d.',d,nZ,nrows(Zop));
    assert(isequal(size(Pmat),[1,1]) && isequal(size(Pmat{1,1}),[1,nZ]),'d=%d: Pmat must be 1 x %d.',d,nZ);
    assert(numel(prog1.decvartable)-n0==nZ,'d=%d: %d decision variables expected.',d,nZ);
    assert(numel(unique(prog1.decvartable))==numel(prog1.decvartable),'Decision variables must be distinct.');
    assert(isstruct(Pop) && isequal(sort(fieldnames(Pop)),{'P';'Z'}),'Pop must be a struct with fields P and Z.');
    assert(isequal(size(Pop.P),size(Pmat)) && isequal(size(Pop.Z),size(Zop)),'Pop.P and Pop.Z must be Pmat and Zop.');
    assert(isequal(Pop.P{1,1}.dvarname,Pmat{1,1}.dvarname),'Pop.P must hold the decision variables of Pmat.');
end
end

function case_defaults()
% degs omitted = degree 0; opts omitted = default options
[prog,dims,vars,dom,depmat] = setup(1,true);
[~,~,~,Z5] = lpivar_space(prog,dims,vars,dom,depmat);                       % DJ (CC), 11/28/2026
[~,~,~,Z6] = lpivar_space(prog,dims,vars,dom,depmat,0);                     % DJ (CC), 11/28/2026
[~,~,~,Z7] = lpivar_space(prog,dims,vars,dom,depmat,0,struct());            % DJ (CC), 11/28/2026
assert(nrows(Z5)==3 && nrows(Z6)==3 && nrows(Z7)==3,'Degree 0: 3 rows of Zop expected.');
depmat.out = 1;
[~,~,~,Z8] = lpivar_space(prog,dims,vars,dom,depmat,1);                     % DJ (CC), 11/28/2026
assert(nrows(Z8)==10,'Numeric output dependence 1 must act as true.');
end

function case_vector_output()
% outputs of dimensions 2 and 1, both on s: one block row of Pmat per output, 3 monomials
% (d=0) of Zop per output, 6 rows in all
[prog,dims,vars,dom,depmat] = setup([2;1],[true;true]);
n0 = numel(prog.decvartable);
[prog,Pop,Pmat,Zop] = lpivar_space(prog,dims,vars,dom,depmat,0);            % DJ (CC), 11/28/2026
assert(nrows(Zop)==6,'Expected 6 rows of Zop, got %d.',nrows(Zop));
assert(isequal(size(Pmat),[2,2]),'Pmat must be a 2 x 2 cell: an output block row, a block of Zop for each output.');
nr = [2,1];
for i=1:2
    for j=1:2
        assert(isequal(size(Pmat{i,j}),[nr(i),3]),'Pmat{%d,%d} must be %d x 3.',i,j,nr(i));
    end
end
assert(numel(prog.decvartable)-n0==2*3+2*3+1*3+1*3,'18 decision variables expected.');
assert(isequal(size(Pop.P),[2,2]) && isequal(size(Pop.P{2,1}),[1,3]) && isequal(size(Pop.Z),size(Zop)),'Pop.P and Pop.Z must be Pmat and Zop.');
names = [Pmat{1,1}.dvarname;Pmat{1,2}.dvarname;Pmat{2,1}.dvarname;Pmat{2,2}.dvarname];
assert(numel(unique(names))==18,'Each entry of Pmat must be a distinct decision variable.');
% output 1 a function of s (3 monomials for d=0), output 2 constant in s (a
% functional of the state: 1 monomial)
[prog,dims,vars,dom,~] = setup([1;1],[true;true]);
depmat = struct('in',1,'out',[true;false]);
[~,~,~,Zop2] = lpivar_space(prog,dims,vars,dom,depmat,0);                   % DJ (CC), 11/28/2026
assert(nrows(Zop2)==4,'Expected 3+1 rows of Zop, got %d.',nrows(Zop2));
end

function case_blocks_match_monopmat()
% Zop stacks monopmat(dims.in,...) for each output, with the depmat of that output
% (the earlier monopmat, monopmat_old, as reference if on the path, see     % DJ (CC), 11/28/2026
% monopmat_depmat)
[prog,dims,vars,dom,depmat] = setup([1;1],[true;true]);
[~,~,~,Zop] = lpivar_space(prog,dims,vars,dom,depmat,1);                    % DJ (CC), 11/28/2026
dm = depmat;    dm.out = repmat(depmat.out(1,:),size(depmat.in,1),1);
%Zm = monopmat_old(dims.in,vars,dom,dm,1,struct());                         % DJ (CC), 11/28/2026 (was)
Zm = monopmat_depmat(dims.in,vars,dom,dm,1,struct());                       % DJ (CC), 11/28/2026
assert(nrows(Zop)==2*nrows(Zm),'Zop must stack two copies of monopmat.');
assert(isequal(Zop.dims.out,[Zm.dims.out;Zm.dims.out]),'Block dimensions must be those of monopmat, stacked.');
assert(isequal(Zop.dims.in,Zm.dims.in),'Input dimensions must be those of monopmat.');
assert(isequal(Zop.vars,Zm.vars) && isequal(Zop.dom,Zm.dom),'Variables and domains must be those of monopmat.');
end

function case_exclude()
% excluding the integral terms leaves the d+1 monomials of the multiplier
[prog,dims,vars,dom,depmat] = setup(1,true);
opts = struct('exclude',{{[false;true;true]}});
[~,~,Pmat,Zop] = lpivar_space(prog,dims,vars,dom,depmat,1,opts);            % DJ (CC), 11/28/2026
assert(nrows(Zop)==2 && isequal(size(Pmat{1,1}),[1,2]),'Only the multiplier monomials (2) must remain.');
% excluding the multiplier leaves the integrals: 4+4
opts = struct('exclude',{{[true;false;false]}});
[~,~,~,Zop] = lpivar_space(prog,dims,vars,dom,depmat,1,opts);               % DJ (CC), 11/28/2026
assert(nrows(Zop)==8,'Only the integral monomials (8) must remain.');
end

function case_functional()
% an output without spatial variable: a functional of the state, whose
% kernel (the integral term) has the monomials of degree <=d in s: 2 for d=1
[prog,dims,~,~,~] = setup(1,true);
vars = struct('in',{{'s'}},'out',{cell(1,0)});
dom = struct('in',[0 1],'out',zeros(0,2));
depmat = struct('in',1,'out',false(1,0));
[~,~,Pmat,Zop] = lpivar_space(prog,dims,vars,dom,depmat,1);                 % DJ (CC), 11/28/2026
assert(nrows(Zop)==2,'Expected 2 rows of Zop, got %d.',nrows(Zop));
assert(isequal(size(Pmat{1,1}),[1,2]),'Pmat must be 1 x 2.');
end

function case_errors()
[prog,dims,vars,dom,depmat] = setup(1,true);
depmat.out = 2;
assert_err(@() lpivar_space(prog,dims,vars,dom,depmat,1),'cannot be set explicitly'); % DJ (CC), 11/28/2026
depmat.out = [0.5];
assert_err(@() lpivar_space(prog,dims,vars,dom,depmat,1),'cannot be set explicitly'); % DJ (CC), 11/28/2026
end


%% ---- bases as input (DJ (CC), 11/26/2026) ------------------------------
function assert_same(A,B,label)
% Outputs {prog,Pop,Pmat,Zop} of two calls must be identical
assert(isequal(A{1},B{1}),'%s: programs differ.',label);
assert(isequal(size(A{3}),size(B{3})),'%s: sizes of Pmat differ.',label);
for k=1:numel(A{3})
    assert(isequal(A{3}{k}.C,B{3}{k}.C) && isequal(A{3}{k}.dvarname,B{3}{k}.dvarname) ...
        && isequal(A{3}{k}.matdim,B{3}{k}.matdim),'%s: Pmat{%d} differs.',label,k);
end
assert(isequal(A{4},B{4}),'%s: Zop differs.',label);
end

function case_basis_form()
% A basis Z of the state (factors on all its variables) and the output
% space as a struct or a basis: the output of the function spaces with the
% same numbers of copies. Outputs: scalar on s (degrees 0-2), of sizes 2
% and 1 on s, a functional (no variables), and on s1 and s2 separately
% with degs.out per output variable
[prog,dims,vars,dom,depmat] = setup(1,true);
x1 = polyopvar('x1',polynomial({'s'}),[0,1]);
y = polyopvar('y',polynomial({'s'}),[0,1]);
out_s = struct('dims',1,'vars',{{'s'}},'dom',[0 1]);
for d=0:2
    A = cell(1,4);  B = A;  C = A;
    [A{:}] = lpivar_space(prog,dims,vars,dom,depmat,d);                     % DJ (CC), 11/28/2026
    [B{:}] = piesos_lpivar(prog,x1,out_s,d);
    [C{:}] = piesos_lpivar(prog,x1,y,d);       % the output space of a basis
    assert_same(A,B,sprintf('d=%d, output struct',d));
    assert_same(A,C,sprintf('d=%d, output basis',d));
end
% sizes 2 and 1 (depmat of the output omitted: all variables)
[prog,dims,vars,dom,depmat] = setup([2;1],[true;true]);
[A{:}] = lpivar_space(prog,dims,vars,dom,depmat,1);                         % DJ (CC), 11/28/2026
[B{:}] = piesos_lpivar(prog,x1,struct('dims',[2;1],'vars',{{'s'}},'dom',[0 1]),1);
assert_same(A,B,'outputs of sizes 2 and 1');
% a functional: no output variables
dimsF = struct('in',1,'out',1);
varsF = struct('in',{{'s'}},'out',{cell(1,0)});
domF = struct('in',[0 1],'out',zeros(0,2));
depF = struct('in',1,'out',false(1,0));
[A{:}] = lpivar_space(prog,dimsF,varsF,domF,depF,1);                        % DJ (CC), 11/28/2026
[B{:}] = piesos_lpivar(prog,x1,struct('dims',1),1);
assert_same(A,B,'functional');
% two outputs, on s1 and on s2, degs.out [1 2] over (s1,s2), exclude
dom2 = [0 1;0 2];
xb = polyopvar('xb',polynomial({'s1','s2'}),dom2);
prog2 = piesos_program(xb);
dims2 = struct('in',1,'out',[1;1]);
vars2 = struct('in',{{'s1','s2'}},'out',{{'s1','s2'}});
doms2 = struct('in',dom2,'out',dom2);
dep2 = struct('in',[1 1],'out',logical([1 0;0 1]));
degs2 = struct('in',1,'out',[1 2]);
opts2 = struct('exclude',{{[false;false;true]}});
[A{:}] = lpivar_space(prog2,dims2,vars2,doms2,dep2,degs2,opts2);            % DJ (CC), 11/28/2026
[B{:}] = piesos_lpivar(prog2,xb,struct('dims',[1;1],'vars',{{'s1','s2'}},'dom',dom2,'depmat',logical([1 0;0 1])),degs2,opts2);
assert_same(A,B,'outputs on s1 and s2');
end

function case_basis_mixed()
% A basis x1(s1) o x2(s1,s2), output on (s1,s2): each factor on its own
% variables, 3*9 = 27 rows at degree 0 (not 81), for both types of output
dom2 = [0 1;0 2];
x1 = polyopvar('x1',polynomial({'s1'}),dom2(1,:));
x2 = polyopvar('x2',polynomial({'s1','s2'}),dom2);
Z = dmonomials([x1;x2],[1 1]);
prog = piesos_program([x1;x2]);
out = struct('dims',1,'vars',{{'s1','s2'}},'dom',dom2);
for ot = [1,2]
    [~,~,Pmat,Zop] = piesos_lpivar(prog,Z,out,0,struct('otype',ot));
    assert(nrows(Zop)==27 && isequal(size(Pmat{1,1}),[1,27]),'otype %d: 27 rows of Zop and a 1 x 27 Pmat expected.',ot);
    assert(isequal(logical(full(Zop.ops{1,1}.depmat.in)),[true false;true true]),'otype %d: factors on s1 and on (s1,s2) expected.',ot);
end
% the output space as a basis: an entry with two copies of a variable is not
% an output space; nor is a struct without dims
assert_err(@() piesos_lpivar(prog,Z,otimes(x1,x1),0),'cannot be set explicitly');
assert_err(@() piesos_lpivar(prog,Z,struct('vars',{{'s1'}}),0),'field ''dims''');
assert_err(@() piesos_lpivar(prog,Z),'output space must be specified');
end
