function [prog,L,gam,P,Z,W,info] = PIETOOLS_H2_estimator(PIE,settings)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% [PROG,L,GAM,P,Z,W,INFO] = PIETOOLS_H2_ESTIMATOR(PIE,SETTINGS) computes
% an observer gain L for the PIE                                            % MMP, 11/30/2026
%
%       T x_t = A x + B1 w,      z = C1 x,      y = C2 x + D21 w
%
% and a bound GAM on the H2 norm from w to the estimation error of z, by
% the LPI, posed on 'dopvar' operators and solved as an SDP that minimizes
% gam,
%
%   P >= eppos I,  Z and W free,  gam >= trace(W),
%   [-gam I, C1; 
%   C1', (T'*P)*A + (A'*P)*T + (T'*Z)*C2 + (C2'*Z')*T] <= 0,
%   [W, -(B1'*P + D21'*Z');
%   -(B1'*P + D21'*Z')', P] >= 0,
%
% with P a positive operator, Z and W free operators, and L the gain of
% bounded degree that minimizes ||P*L - Z||^2, an approximation of
% P^{-1}*Z. While the solver returns UNKNOWN or INFEASIBLE, the program is
% rebuilt with the degree of the slacks raised by one, up to
% settings.sop.max_raise times. PIEs with an algebraic constraint (K, Kw or
% Ku with rows, e.g. from periodic boundary conditions) are not supported.
% On a box with some |s_k| > 1 the LPI is posed for U*PIE*U', U the         % MMP, 12/06/2026
% unitary change of variables onto the unit box (EXEC_UNITBOX), and L, P,   % MMP, 12/06/2026
% Z and W are returned on the domain of the PIE; gam is invariant.          % MMP, 12/06/2026
%
% INPUT
% - PIE:      'pie_struct' object of a PIE (any number of variables),       % MMP, 11/30/2026
%             initialized when its T is not yet an 'opvar' object; T, A,
%             B1, C1, C2 and D21 'opvar' objects; Tw and D11 zero or
%             absent; K, Kw, Ku empty or without rows; its other
%             operators are not used; C2 with at least one row              % MMP, 11/30/2026
%             (a sensed output), else an error;
% - settings: (optional) 'struct' of LPI settings:
%               lpi.pos   the storage row of P;
%               lpi.var   field deg, a 1x3 'cell': deg{1} the degrees of
%                         Z and W;
%               eppos     the margin of P on every space (eppos2, when
%                         set, the margin on L2);
%               sos_opts  solver options;
%               sop       the options of the executives, among them dw_P,
%                         the degree raise of the slacks, and max_raise.
%             Default: the 'light' tier.
%
% OUTPUT
% - prog:     'struct', the solved LPI program;
% - L:        'opvar' object, the observer gain from y to the state ([] when
%             the solver returned no solution);
% - gam:      double, the certified bound; NaN when the solver returned no
%             value;
% - P, Z, W:  'opvar' objects, the solved P, Z and W;
% - info:     'struct' with fields
%               status     char: 'optimal', 'inaccurate', 'infeasible',
%                          'unbounded', 'unknown' or 'residual' (cuADMM,
%                          which decides no feasibility: never certified);
%               certified  logical, true when status is 'optimal' or
%                          'inaccurate';
%               form ('est'), gam, gam_lpi (equal to gam), nv;
%               P, Z, W    as the outputs;
%               G          'opvar' object, the gain L; inv  'struct', the
%                          diagnostics of the computation of L (output INFO
%                          of GETOBSERVER, method 'qp': the field qp;
%                          no inverse of P is formed);
%               dw, hist, slack, degrees, terms, shape, dual, dual_norm1
%                          the last raise and the loop history, the slack
%                          mode, its degrees and terms, the size of the SDP,
%                          and the dual kernel of the negativity constraint
%                          with its 1-norm.
%               unitbox    [] when not mapped; else the 'struct' of         % MMP, 12/06/2026
%                          EXEC_UNITBOX, whose field PIE is the PIE of      % MMP, 12/06/2026
%                          prog and dual (the unit box).                    % MMP, 12/06/2026
%
% For support, contact M. Peet, Arizona State University at mpeet@asu.edu

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - PIETOOLS_H2_estimator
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
% DJ, 11/21/2026: Error for a PIE with an algebraic constraint (K, Kw, Ku
%                with rows);
% MMP, 11/24/2026: Error for a PIE without sensed output (C2 without rows):
%                no estimation is possible; the LPI was solved and a bound
%                returned with no gain. Help: C2 needs a row.
% MMP, 11/30/2026: The error for a PIE in two or more variables removed
%                (maintainer, 11/30): the LPI, the storage, the slacks,
%                TRACE_RN and GETOBSERVER (method 'qp') are N-D, so L is
%                extracted in every dimension.
% MMP, 12/06/2026: The LPI is posed on the unit box (EXEC_UNITBOX), and L,
%                P, Z, W (info.P, Z, W, G) are mapped back to the domain of
%                the PIE; info.unitbox. On a domain away from [0,1] the
%                monomials of the LPI let MOSEK certify false stability and
%                gain LPIs (record cleaning/private/domain_scaling_1203). A PIE
%                on a box within [-1,1]^n is not mapped: no monomial exceeds 1
%                in modulus there, and the map of the DDE boxes [-1,0] cost
%                the library certificates of DDE18 and DDE24.
% DB 12/08/2026: The result message gives the upper bound for the closed-loop
%   H_2 norm with the estimator (EXEC_REPORT), with a warning if the solver
%   is 'inaccurate' or eta > 1e-6.

% Default settings; check the PIE
if nargin<2 || isempty(settings),  settings = lpisettings('light'); end
if ~isa(PIE,'pie_struct')
    error('PIETOOLS_H2_estimator:pie','The PIE should be a ''pie_struct'' object.');
end
PIE = exec_pie(PIE);                        % every operator an 'opvar' or 0
% The LPI on the unit box: on a domain away from [0,1] its monomials grow   % MMP, 12/06/2026
% with the domain and the SDP certified false inequalities; the outputs     % MMP, 12/06/2026
% are mapped back below                                                     % MMP, 12/06/2026
[PIE,ub] = exec_unitbox(PIE);                                               % MMP, 12/06/2026
label = 'H2_estimator';

% Complete the options of the executives and read the tools of the
% dimension of the PIE (storage of P, margins, degrees of Z); boundary
% disturbances and D11 are errors                                           % MMP, 11/30/2026
st = exec_sop_settings(settings);
tl = exec_tools(PIE,st);    nv = tl.nv;
st.sop = tl.sop;    % the options of this dimension
if ~(PIE.Tw==0),    error('PIETOOLS_H2_estimator:Tw','The H2 LPI cannot be solved with disturbances at the boundary.');  end
% if nv>=2,           error('PIETOOLS_H2_estimator:dim2','H2 estimation of PIEs in two or more variables is not supported.'); end % MMP, 11/30/2026 (was)
if ~(PIE.D11==0),   error('PIETOOLS_H2_estimator:D11','Feedthrough D11 is not supported.');          end
eppos = tl.eppos;

% The PIE operators, 'opvar' objects, and the identity on z
Tm = PIE.T;     Am = PIE.A;
% The constraint K x = 0 on the state, if any (empty for most PIEs)
Kcon = PIE.K;   hasK = isa(Kcon,'opvar') && size(Kcon,1)>0;
% PIEs with an algebraic constraint (K, Kw, Ku with rows) are not supported
if any(cellfun(@(n) isa(PIE.(n),'opvar') && size(PIE.(n),1)>0,{'K','Kw','Ku'})) % DJ, 11/21/2026
    error('PIETOOLS_H2_estimator:algebraicConstraint','The H2 estimator synthesis LPI is not supported for PIEs with algebraic constraints.');
end
% A constraint involving the input (Kw nonzero) is not supported; u is zero
if hasK && isa(PIE.Kw,'opvar') && any(cellfun(@(B) ~isempty(B) && any(cellfun(@nnz,B.params(:))),PIE.Kw.C(:)))
    error('PIETOOLS_H2_estimator:constraintInputs','Algebraic constraints involving inputs are currently not supported.');
end
Bw = PIE.B1;    Cz = PIE.C1;
C2m = PIE.C2;   D21m = PIE.D21;
% No sensed output y (C2 without rows): no estimation is possible           % MMP, 11/24/2026
if size(C2m,1)==0                                                           % MMP, 11/24/2026
    error('PIETOOLS_H2_estimator:noOutput','The PIE has no sensed outputs (C2 has no rows); estimation is not possible.'); % MMP, 11/24/2026
end                                                                         % MMP, 11/24/2026
Iz = tl.ident(PIE.C1,1);

% Build and solve, raising the slack degree while the solver returns
% UNKNOWN or INFEASIBLE
[prog,aux] = lpi_solve_loop(@assemble,st,label);
cl = aux.classify;
gam = cl.obj;

% The solved P, Z, W, as 'opvar' objects, and the gain L, an
% approximation of P^{-1}*Z
L = [];     P = [];     Z = [];     W = [];     Gc = [];    iinv = [];
try
    Psol = getsol_lpivar(prog,aux.Pm);  Zsol = getsol_lpivar(prog,aux.Zm);  Wsol = getsol_lpivar(prog,aux.Wm);
    % L of bounded degree minimizing ||P*L - Z||^2
    P = Psol;      Z = Zsol;      W = Wsol;
    [Gc,~,iinv] = getObserver(Psol,Zsol);       L = Gc;
catch ME
    if st.sop.verbose,  fprintf('  [%s] output extraction: %s\n',label,ME.message);  end
end
% L, P, Z, W on the domain of the PIE (U' on the output side of each, U     % MMP, 12/06/2026
% on the input side)                                                        % MMP, 12/06/2026
[L,P,Z,W,Gc] = exec_unitbox(ub,L,P,Z,W,Gc);                                 % MMP, 12/06/2026

% Output struct: solver status, slack, SDP shape, dual kernel, and this LPI
info = exec_info(prog,aux,st,label);
info.form = 'est';      info.gam = gam;     info.gam_lpi = gam;     info.nv = nv;
info.P = P;     info.Z = Z;     info.W = W;     info.G = Gc;    info.inv = iinv;
info.unitbox = ub;  % the map; prog and dual on its PIE (the unit box)      % MMP, 12/06/2026
exec_report(info,st,'h2_cl_estimator',gam);   % DB, 12/08/2026

    function [prog,aux] = assemble(dw)
        % [PROG,AUX] = ASSEMBLE(DW) builds the H2 estimator LPI with the
        % slack degrees raised by settings.sop.dw_P + DW.
        % INPUT  dw:    nonnegative integer, the raise of this pass.
        % OUTPUT prog:  'struct', the LPI program;
        %        aux:   'struct' with fields obj (the 'dpvar' gam), Pm, Zm, Wm
        %               ('dopvar' P, Z, W), li (the info of the slack of
        %               the negativity constraint), form.
        % New program; record the equality rows when the dual is kept
        prog = lpiprogram(PIE.vars(:,1),PIE.vars(:,2),PIE.dom,st);
        if st.sop.keepdual,     prog.sopeq = {};    end
        % gam >= 0 as the objective
        [prog,gamv] = lpidecvar(prog,'gam');
        prog = lpi_ineq(prog,gamv);
        prog = lpisetobj(prog,gamv);
        % P >= eppos I; Z free from y to the state; W free on the space of w
        [spx,dmx] = opvar_space_list(Tm,'out');
        [prog,Pm] = tl.storage(prog,Tm,'out');
        Pm = Pm + tl.eye(1,eppos);
        [spy,dmy] = opvar_space_list(C2m,'out');
        [prog,Zm] = lpivar(prog,struct('out',dmx,'in',dmy),struct('out',{spx},'in',{spy}),tl.dom,tl.zdeg);
        [spw,dmw] = opvar_space_list(Bw,'in');
        [prog,Wm] = lpivar(prog,dmw,spw,tl.dom,tl.zdeg);
        % The negativity (Dneg) and positivity (Dpos) constraints
        % The state block, with K'*Z_K + Z_K'*K if K is given
        X22 = (Tm'*Pm)*Am + (Am'*Pm)*Tm + (Tm'*Zm)*C2m + (C2m'*Zm')*Tm;
        if hasK,    [prog,X22] = exec_kmult(prog,X22,Kcon,Tm,tl.dom,Pm);    end
        Dneg = [-(gamv*Iz),  Cz;
                Cz',         X22];
        D12 = Bw'*Pm + on_registry(D21m',Zm')*Zm';
        Dpos = [Wm,       -D12;
                -D12',    Pm];
        % Dneg <= 0 and Dpos >= 0: the 'stock' slacks and equalities, or the
        % slacks sized from P
        if strcmp(st.sop.slack,'stock')
            [prog,Nneg] = tl.slack(prog,Dneg);
            [prog,tag] = lpi_eq(prog,Nneg + Dneg,'symmetric');
            li = struct('tag',tag,'degrees',[],'terms',[]);
            [prog,Npos] = tl.slack(prog,Dpos);
            prog = lpi_eq(prog,Npos - Dpos,'symmetric');
        else
            o = struct('like',Pm,'dw',st.sop.dw_P+dw,'margin',st.sop.margin,'cap',tl.capfor(Dneg));
            [prog,~,li] = lpi_ineq(prog,-Dneg,o);
            op = o;     op.cap = tl.capfor(Dpos);       % its own variables
            [prog,~,~] = lpi_ineq(prog,Dpos,op);
        end
        % gam >= trace(W)
        prog = lpi_ineq(prog,gamv - trace_rn(Wm));
        aux = struct('obj',gamv,'Rm',[],'Qm',[],'Pm',Pm,'Zm',Zm,'Wm',Wm,'li',li,'form','est');
    end
end
