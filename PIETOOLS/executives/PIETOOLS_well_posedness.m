function [prog,P,R,omega,info] = PIETOOLS_well_posedness(PIE,settings)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% [PROG,P,R,OMEGA,INFO] = PIETOOLS_WELL_POSEDNESS(PIE,SETTINGS) tests
% well-posedness of the PIE                                                 % MMP, 11/30/2026
%
%       T x_t = A x
%
% by the LPI, posed on 'dopvar' operators and solved as an SDP,
%
%   P >= eppos I,  R >= I,
%   T'*P*A + A'*P*T - 2*omega*T'*P*T <= 0,
%   (T - A)*R*(T - A)' - eppos I >= 0,
%
% with P and R positive operators and omega = -settings.epneg. While the
% solver returns UNKNOWN or INFEASIBLE, the program is rebuilt with the
% degree of both slacks raised by one, up to settings.sop.max_raise_feas
% (its entry of the dimension; or max_raise) times.                         % MMP, 11/30/2026
% On a box with some |s_k| > 1 the LPI is posed for U*PIE*U', U the         % MMP, 12/06/2026
% unitary change of variables onto the unit box (EXEC_UNITBOX), and P and   % MMP, 12/06/2026
% R are returned on the domain of the PIE; omega is invariant.              % MMP, 12/06/2026
%
% INPUT
% - PIE:      'pie_struct' object of a PIE (any number of variables),       % MMP, 11/30/2026
%             initialized when its T is not yet an 'opvar' object; T and An
%             'opvar' objects; its other operators are not used; K empty
%             (a constraint K x = 0 on the state, e.g. periodic BCs, is an
%             error);                                                       % MMP, 11/30/2026
% - settings: (optional) 'struct' of LPI settings:
%               lpi.pos   the storage row of P and R;
%               eppos     the margin of P and of the surjectivity condition
%                         (eppos2, when set, the margin on L2);
%               epneg     minus omega;
%               sos_opts  solver options;
%               sop       the options of the executives, among them dw_feas
%                         (the degree raise of the slacks; else dw_P),
%                         max_raise_feas and eppos_stab (the margin of P,
%                         in place of eppos and eppos2).
%             Default: the 'heavy' tier with sos_opts.simplify 1,
%             eppos = eppos2 = 1e-2, epneg 0.
%
% OUTPUT
% - prog:     'struct', the solved LPI program;
% - P, R:     'opvar' objects, the solved P and R ([] when the solver
%             returned no solution);
% - omega:    double, the omega of the LPI;
% - info:     'struct' with fields
%               status     char: 'optimal', 'inaccurate', 'infeasible',
%                          'unbounded', 'unknown' or 'residual' (cuADMM,
%                          which decides no feasibility: never certified);
%               certified  logical, true when status is 'optimal' or
%                          'inaccurate';
%               omega, eppos   as posed;
%               D1, D2     'dopvar' objects, the two constrained operators;
%               maxre      double, with settings.sop.witness the largest
%                          real part of the eigenvalues of the Legendre
%                          discretization of (A,T), else NaN;
%               witness    'struct' of that discretization ([] if none);
%               dw, hist, slack, degrees, terms, shape, dual, dual_norm1
%                          the last raise and the loop history, the slack
%                          mode, the degrees and terms of the slack of the
%                          dissipativity constraint, the size of the SDP,
%                          and the dual kernel of that constraint with its
%                          1-norm.
%               unitbox    [] when not mapped; else the 'struct' of         % MMP, 12/06/2026
%                          EXEC_UNITBOX, whose field PIE is the PIE of      % MMP, 12/06/2026
%                          prog, D1, D2 and dual (the unit box).            % MMP, 12/06/2026
%
% For support, contact M. Peet, Arizona State University at mpeet@asu.edu

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - PIETOOLS_well_posedness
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
% Initial coding MMP, 10/08/2026
% MMP, 11/30/2026: The error for a PIE in two or more variables removed
%                (maintainer, 11/30): the two LPIs, the storage and the
%                slacks are N-D; dw_feas and max_raise_feas are already
%                reduced to the entry of the dimension by EXEC_TOOLS. The
%                margin of R posed as a scalar: [1;1] was the 1-D layout
%                (R^k, L2) and errors in two or more variables.
% MMP, 12/06/2026: The LPI is posed on the unit box (EXEC_UNITBOX), and P,
%                R are mapped back to the domain of the PIE; info.unitbox.
%                On a domain away from [0,1] the monomials of the LPI let
%                MOSEK certify false stability and gain LPIs (record
%                cleaning/private/domain_scaling_1203). A PIE
%                on a box within [-1,1]^n is not mapped: no monomial exceeds 1
%                in modulus there, and the map of the DDE boxes [-1,0] cost
%                the library certificates of DDE18 and DDE24.
% DB 12/08/2026: The result message is "A well-posedness certificate was
%   successfully computed." (EXEC_REPORT); the numerical spectrum max Re is
%   no longer printed, only returned in info.maxre, and a warning is issued
%   if it is above omega by more than 1e-3, the solver is 'inaccurate' or
%   eta > 1e-6.

% Default settings; complete the options of the executives; check the PIE
if nargin<2 || isempty(settings)
    settings = lpisettings('heavy');
    settings.sos_opts.simplify = 1;
    settings.eppos = 1e-2;  settings.eppos2 = 1e-2;   settings.epneg = 0;
end
label = 'well_posedness';
st = exec_sop_settings(settings);
if ~isa(PIE,'pie_struct'),  error('PIETOOLS_well_posedness:pie','The PIE should be a ''pie_struct''.');  end
PIE = exec_pie(PIE);                        % every operator an 'opvar' or 0
% The LPI on the unit box: on a domain away from [0,1] its monomials grow   % MMP, 12/06/2026
% with the domain and the SDP certified false inequalities; the outputs     % MMP, 12/06/2026
% are mapped back below                                                     % MMP, 12/06/2026
[PIE,ub] = exec_unitbox(PIE);                                               % MMP, 12/06/2026
% if PIE.dim>=2,  error('PIETOOLS_well_posedness:dim','Well-posedness analysis of PDEs in two or more variables is currently not supported.');   end % MMP, 11/30/2026 (was)
% With a constraint K x = 0 (auxiliary states) the range of T - A is a
% proper subspace: the surjectivity condition below cannot hold
if isa(PIE.K,'opvar') && size(PIE.K,1)>0
    error('PIETOOLS_well_posedness:K','PIEs with an algebraic constraint K are not supported.');
end

% Tools of the dimension of the PIE (storage, 'stock' slack, margins);
% omega, and the degree raise and raise count of a feasibility LPI
tl = exec_tools(PIE,st);
st.sop = tl.sop;    % the options of this dimension
eppos = tl.eppos;   omega = -tl.epneg;
if ~isempty(st.sop.eppos_stab),     eppos(:) = st.sop.eppos_stab;   end
dwbase = st.sop.dw_P;
if ~isempty(st.sop.dw_feas),    dwbase = st.sop.dw_feas(1);     end
if ~isempty(st.sop.max_raise_feas)
    st.sop.max_raise = st.sop.max_raise_feas(1);    % the entry of the dimension (EXEC_TOOLS) % MMP, 11/30/2026
end

% The PIE operators, 'opvar' objects
Tm = PIE.T;     Am = PIE.A;

% Build and solve, raising the slack degrees while the solver returns
% UNKNOWN or INFEASIBLE
[prog,aux] = lpi_solve_loop(@assemble,st,label);
cl = aux.classify;

% The solved P and R, as 'opvar' objects
P = [];     R = [];
try
    P = getsol_lpivar(prog,aux.Pm);
    R = getsol_lpivar(prog,aux.Rm);
catch ME
    if st.sop.verbose,  fprintf('  [%s] solution extraction: %s\n',label,ME.message);  end
end
% P, R on the domain of the PIE, U'*P*U and U'*R*U                          % MMP, 12/06/2026
[P,R] = exec_unitbox(ub,P,R);                                               % MMP, 12/06/2026

% Output struct: solver status, slack, SDP shape, dual kernel, and this LPI
info = exec_info(prog,aux,st,label);
info.omega = omega;     info.eppos = eppos;
info.D1 = aux.Dm1;      info.D2 = aux.Dm2;
info.unitbox = ub;  % the map; prog, D1, D2, dual on its PIE (the unit box) % MMP, 12/06/2026

% Numerical witness: the spectrum of the discretized pencil (A,T)
info.witness = [];      info.maxre = NaN;
if st.sop.witness
    Wt = pie_witness(PIE,'rate',st.sop);
    info.witness = Wt;
    if Wt.ok,   info.maxre = Wt.maxre;  end
end
% Result message; the witness only enters as a warning on a mismatch      % DB, 12/08/2026
exec_report(info,st,'wellposedness',NaN,~isnan(info.maxre) && info.maxre>omega+1e-3);  % DB, 12/08/2026

    function [prog,aux] = assemble(dw)
        % [PROG,AUX] = ASSEMBLE(DW) builds the well-posedness LPI with both
        % slack degrees raised by DWBASE + DW.
        % INPUT  dw:    nonnegative integer, the raise of this pass.
        % OUTPUT prog:  'struct', the LPI program;
        %        aux:   'struct' with fields obj ([]: a feasibility LPI), Pm,
        %               Rm ('dopvar' P and R), Dm1, Dm2 (the two
        %               constrained operators), li (the info of the slack of
        %               Dm1, with degrees2 the degrees of the slack of Dm2).
        % New program; record the equality rows when the dual is kept
        prog = lpiprogram(PIE.vars(:,1),PIE.vars(:,2),PIE.dom,st);
        if st.sop.keepdual,     prog.sopeq = {};    end
        % P >= eppos I on the output space of T, R >= I on its input space
        [prog,Pm] = tl.storage(prog,Tm,'out');
        [prog,Rm] = tl.storage(prog,Tm,'in');
        I1 = tl.eye(1,eppos);
        Pm = Pm + I1;
%       Rm = Rm + tl.eye(2,[1;1]);                                          % MMP, 11/30/2026 (was)
        Rm = Rm + tl.eye(2,1);      % margin 1 on every space (N-D)         % MMP, 11/30/2026
        % Dissipativity Dm1 <= 0 and surjectivity Dm2 >= 0
        Dm1 = Tm'*Pm*Am + Am'*Pm*Tm;
        if omega~=0,    Dm1 = Dm1 - 2*omega*(Tm'*Pm*Tm);    end
        TA = Tm - Am;
        Dm2 = TA*Rm*TA' - I1;
        % The 'stock' slacks and equalities, or the slacks sized from P and R
        if strcmp(st.sop.slack,'stock')
            [prog,N1] = tl.slack(prog,Dm1);
            [prog,tag] = lpi_eq(prog,Dm1+N1,'symmetric');
            [prog,N2] = tl.slack(prog,Dm2);
            prog = lpi_eq(prog,Dm2-N2,'symmetric');
            li = struct('tag',tag,'degrees',[],'terms',[]);
        else
            % The slack of Dm1 sized from P, that of Dm2 from R
            o1 = struct('like',Pm,'dw',dwbase+dw,'margin',st.sop.margin,'cap',tl.capfor(Dm1));
            [prog,~,li] = lpi_ineq(prog,-Dm1,o1);
            o2 = struct('like',Rm,'dw',dwbase+dw,'margin',st.sop.margin,'cap',tl.capfor(Dm2));
            [prog,~,li2] = lpi_ineq(prog,Dm2,o2);
            li.degrees2 = li2.degrees;
        end
        aux = struct('obj',[],'Pm',Pm,'Rm',Rm,'Dm1',Dm1,'Dm2',Dm2,'li',li);
    end
end
