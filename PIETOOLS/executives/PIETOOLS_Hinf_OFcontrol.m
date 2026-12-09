function [prog,Kc,gam,info] = PIETOOLS_Hinf_OFcontrol(PIE,settings)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% [PROG,KC,GAM,INFO] = PIETOOLS_HINF_OFCONTROL(PIE,SETTINGS)
% computes a dynamic output feedback controller for the PIE
%
%       T x_t = A x + B1 w + B2 u,
%       z = C1 x + D11 w + D12 u,       y = C2 x + D21 w      (D22 = 0),
%
% in the form of the PIE
%
%       TK xK_t = AK xK + BK y,         u = CK xK + DK y,
%
% and a bound GAM on the L2 gain from w to z of the closed loop, by an LPI
% from Jungbae Chun: the primal KYP lemma (Theorem 11(a) of Shivakumar
% et al.) applied to the closed loop with state [x; xK], after a congruence
% transformation and the change of variables An, Bn, Cn, Dn of the free
% operators Q, U. The LPI minimizes gam over the positive operators R, V and
% the free operators Q, U, An, Bn, Cn, Dn such that
%       TK = T'(QU - T), with
%     T'*Q = R,   T'T*U = V,   [R T'T; T'T V] >= 0,   Phi <= 0,
%     Phi = [ He(Q'A+Bn C2)        An+(A+B2 Dn C2)'T    Q'B1+Bn D21         C1'+C2'Dn'D12'
%             .                    He(T'(A U+B2 Cn))    T'(B1+B2 Dn D21)    U'C1'+Cn'D12'
%             .                    .                    -gam I              D11'+D21'Dn'D12'
%             .                    .                    .                   -gam I ],
%     and the controller is recovered by:
%     DK = Dn,  CK = Dn C2 U - Cn,  BK = Bn - Q'B2 Dn,
%     AK = BK C2 U + Q'(A U + B2 Cn) - An.
% No PI operator is inverted, and TK is not fixed to T: it is recovered from
% the solution. Here, He(X) = X + X' and the lower triangle of Phi is its
% adjoint. The operators are 'opvar' containers, so the PIE may be in any
% number of variables (1-D, 2-D, ...).
% While the solver returns UNKNOWN or INFEASIBLE, the program is rebuilt with
% the degree of the negativity slack raised by one, up to settings.sop.max_raise
% times.
% On a box with some |s_k| > 1 the LPI is posed for U*PIE*U', U the         % MMP, 12/06/2026
% unitary change of variables onto the unit box (EXEC_UNITBOX), and the     % MMP, 12/06/2026
% controller and info.sol are returned on the domain of the PIE; gam is     % MMP, 12/06/2026
% invariant.                                                                % MMP, 12/06/2026
%
% INPUT
% - PIE:      'pie_struct' object, initialized when its T is not yet an
%             'opvar' object, with T, A, B1, B2, C1, D11, D12, C2 and D21
%             'opvar' objects, and D22 zero; Tw and Tu zero or absent (no
%             disturbance or input at the boundary), and no algebraic
%             constraint K;
% - settings: (optional) 'struct' of LPI settings:
%               lpi.pos   the storage row of R and V;
%               eppos, eppos2   margins of R and V; the free operators Q and U
%                       rescale R and V, and with the margin 1e-4 of the
%                       tiers the solver stalls (status 'unknown')
%                       on the examples tried, so eppos = eppos2 = 1e-7 is
%                       advised;
%               sos_opts  solver options;
%               sop     the options of the executives: dw_Q, the
%                       degree raise of the slack, max_raise,
%                       gam_fixed (a positive double: solve the
%                       feasibility LPI at gam = gam_fixed), and
%                       coupling_margin (default 0: the coupling LPI is
%                       required to hold with R and V reduced by this
%                       multiple of the identity).
%             Default: the 'light' tier.
%
% OUTPUT
% - prog:     'struct', the solved LPI program;
% - Kc:       'struct' with fields TK, AK, BK, CK, DK, the 'opvar' objects
%             of the controller PIE above, and G, a 'struct' with the same
%             five fields; [] when the solver returned no solution or the
%             controller could not be recovered;
% - gam:      double, the certified closed-loop bound; with gam_fixed,
%             gam_fixed when certified and Inf otherwise; NaN when the
%             solver returned no value;
% - info:     'struct' with fields
%               status     char: 'optimal', 'inaccurate', 'infeasible',
%                          'unbounded', 'unknown' or 'residual' (cuADMM,
%                          which decides no feasibility: never certified);
%               certified  logical, true when status is 'optimal' or
%                          'inaccurate';
%               form ('OF'), gam, gam_fixed ([]), nv;
%               sol        'struct' of the solved 'opvar' operators Q, U, An,
%                          Bn, Cn, Dn, R and V;
%               K          'dopvar' object, the LPI operator Phi;
%               dw, hist, slack, degrees, terms, shape, dual, dual_norm1
%                          the last raise and the loop history, the slack
%                          mode, its degrees and terms, the size of the SDP,
%                          and the dual kernel of the negativity constraint
%                          with its 1-norm.
%               unitbox    [] when not mapped; else the 'struct' of         % MMP, 12/06/2026
%                          EXEC_UNITBOX, whose field PIE is the PIE of      % MMP, 12/06/2026
%                          prog, info.K and dual (the unit box).            % MMP, 12/06/2026
%
% NOTES
% - The closed loop of the PIE and the controller is a PIE with state
%   [x; xK]; as TK carries factors of T, its L2 gain is tested in the form
%   'Q' (T'*Q = R) of the gain LPI.
%
% See also CLOSEDLOOPPIE, PIETOOLS_HINF_GAIN.
%
% For support, contact M. Peet, Arizona State University at mpeet@asu.edu

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - PIETOOLS_Hinf_OFcontrol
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
% Initial coding: DB 10/31/2026, based on formulation and code of Jungbae Chun
% MMP, 12/06/2026: The LPI is posed on the unit box (EXEC_UNITBOX), and the
%                controller Kc and info.sol are mapped back to the domain of
%                the PIE; info.unitbox. On a domain away from [0,1] the
%                monomials of the LPI let MOSEK certify false stability and
%                gain LPIs (record cleaning/private/domain_scaling_1203). A PIE
%                on a box within [-1,1]^n is not mapped: no monomial exceeds 1
%                in modulus there, and the map of the DDE boxes [-1,0] cost
%                the library certificates of DDE18 and DDE24.
% DB 12/08/2026: The result message gives the upper bound for the closed-loop
%   H_inf norm with the controller (EXEC_REPORT), with a warning if the
%   solver is 'inaccurate' or eta > 1e-6.

% Default settings; check the PIE
if nargin<2 || isempty(settings),  settings = lpisettings('light'); end

if ~isa(PIE,'pie_struct')
    error('PIETOOLS_Hinf_OFcontrol:pie','The PIE should be a ''pie_struct'' object.');
end
PIE = exec_pie(PIE);                        % every operator an 'opvar' or 0
% The LPI on the unit box: on a domain away from [0,1] its monomials grow   % MMP, 12/06/2026
% with the domain and the SDP certified false inequalities; the outputs     % MMP, 12/06/2026
% are mapped back below                                                     % MMP, 12/06/2026
[PIE,ub] = exec_unitbox(PIE);                                               % MMP, 12/06/2026
label = 'Hinf_OFcontrol';

% Complete the options of the executives and read the tools of the
% dimension of the PIE
st = exec_sop_settings(settings);
tl = exec_tools(PIE,st);    nv = tl.nv;
st.sop = tl.sop;    % the options of this dimension
if ~(PIE.Tw==0) || ~(PIE.Tu==0)
    error('PIETOOLS_Hinf_OFcontrol:Tw','The LPI cannot be solved for systems with disturbances or inputs at the boundary.');
end
if ~(PIE.D22==0)
    error('PIETOOLS_Hinf_OFcontrol:D22','The LPI is posed for D22 = 0 (the controller depends on y only through the state).');
end
if isa(PIE.K,'opvar') && size(PIE.K,1)>0
    error('PIETOOLS_Hinf_OFcontrol:K','PIEs with an algebraic constraint K are not supported.');
end
eppos = tl.eppos;
cmar = 0;   if isfield(st.sop,'coupling_margin') && ~isempty(st.sop.coupling_margin),  cmar = st.sop.coupling_margin;   end
gfix = [];  if isfield(st.sop,'gam_fixed') && ~isempty(st.sop.gam_fixed) && st.sop.gam_fixed~=0,    gfix = st.sop.gam_fixed;    end

% The PIE operators, 'opvar' objects, and the identities on w and z
Tm = PIE.T;     Am = PIE.A;
Bw = PIE.B1;    Bu = PIE.B2;
Cz = PIE.C1;    Dzw = PIE.D11;      Dzu = PIE.D12;
Cy = PIE.C2;    Dyw = PIE.D21;
Iw = tl.ident(PIE.B1,2);    Iz = tl.ident(PIE.C1,1);

% The spaces of the free operators, as lists of the variables of each space
% (Q in -> out, U, An in -> in, Bn y -> in, Cn in -> u, Dn y -> u)
[sp_in,dm_in]   = opvar_space_list(Tm,'in');
[sp_out,dm_out] = opvar_space_list(Tm,'out');
[sp_u,dm_u]     = opvar_space_list(Bu,'in');        % the actuator input u
[sp_y,dm_y]     = opvar_space_list(Cy,'out');       % the observed output y

% Build and solve, raising the slack degree while the solver returns
% UNKNOWN or INFEASIBLE
[prog,aux] = lpi_solve_loop(@assemble,st,label);
cl = aux.classify;
certified = any(strcmp(cl.status,{'optimal','inaccurate'}));
if isempty(gfix),   gam = cl.obj;
elseif certified,   gam = gfix;
else,               gam = Inf;
end

% The solved operators, and the controller recovered from them
Kc = [];    sol = struct();
try
    for f = {'Q','U','An','Bn','Cn','Dn','R','V'}
        sol.(f{1}) = getsol_lpivar(prog,aux.(f{1}));
    end
    % The controller from the change of variables, with no inverse
    DK = sol.Dn;
    CK = DK*Cy*sol.U - sol.Cn;
    BK = sol.Bn - sol.Q'*Bu*DK;
    AK = BK*Cy*sol.U + sol.Q'*(Am*sol.U + Bu*sol.Cn) - sol.An;
    TK = Tm'*(sol.Q*sol.U - Tm);
    % The controller, 'opvar' objects, also in the field G
    Kc = struct('TK',TK,'AK',AK,'BK',BK,'CK',CK,'DK',DK);
    Kc.G = struct('TK',TK,'AK',AK,'BK',BK,'CK',CK,'DK',DK);
catch ME
    if st.sop.verbose,  fprintf('  [%s] controller recovery: %s\n',label,ME.message);  end
end
% The controller and the solved operators on the domain of the PIE (U' on   % MMP, 12/06/2026
% the output side of each, U on the input side)                             % MMP, 12/06/2026
[Kc,sol] = exec_unitbox(ub,Kc,sol);                                         % MMP, 12/06/2026

% Output struct: solver status, slack, SDP shape, dual kernel, and this LPI
info = exec_info(prog,aux,st,label);
info.form = 'OF';   info.gam = gam;     info.gam_fixed = gfix;  info.nv = nv;
info.sol = sol;
info.K = aux.Km;
info.unitbox = ub;  % the map; prog, info.K, dual on its PIE (the unit box) % MMP, 12/06/2026
exec_report(info,st,'hinf_cl_control',gam);   % DB, 12/08/2026

    function [prog,aux] = assemble(dw)
        % [PROG,AUX] = ASSEMBLE(DW) builds the synthesis LPI with the slack
        % degree raised by settings.sop.dw_Q + DW.
        % INPUT  dw:    nonnegative integer, the raise of this pass.
        % OUTPUT prog:  'struct', the LPI program;
        %        aux:   'struct' with fields obj (the 'dpvar' gam), Q, U, An,
        %               Bn, Cn, Dn, R, V ('dopvar' objects), Km (the LPI
        %               operator), Nm (the slack), li (the info of the
        %               slack), form.
        % New program; record the equality rows when the dual is kept
        prog = lpiprogram(PIE.vars(:,1),PIE.vars(:,2),PIE.dom,st);
        if st.sop.keepdual,     prog.sopeq = {};    end
        % gam >= 0 as the objective, or the fixed gain
        if isempty(gfix)
            [prog,gamv] = lpidecvar(prog,'gam');
            prog = lpi_ineq(prog,gamv);
            prog = lpisetobj(prog,gamv);
        else
            gamv = gfix;
        end
        % The positive operators R and V, both on the input space of T
        % (V = T'T U)
        [prog,Rm] = tl.storage(prog,Tm,'in');
        [prog,Vm] = tl.storage(prog,Tm,'in');
        if ~all(eppos==0)
            Rm = Rm + tl.eye(2,eppos);      Vm = Vm + tl.eye(2,eppos);
        end
        % The free operators
        dQ = get_lpivar_degs(Rm);       dU = get_lpivar_degs(Vm);
        % Q: in -> out, U and An: in -> in, Bn: y -> in, Cn: in -> u, Dn: y -> u
        sUo = {sp_in,dm_in,sp_in,dm_in};    sCn = {sp_u,dm_u,sp_in,dm_in};
        [prog,Qm]  = lpivar(prog,struct('out',dm_out,'in',dm_in),struct('out',{sp_out},'in',{sp_in}),tl.dom,dQ);
        [prog,Um]  = lpivar(prog,struct('out',sUo{2},'in',sUo{4}),struct('out',sUo(1),'in',sUo(3)),tl.dom,dU);
        [prog,Anm] = lpivar(prog,struct('out',sUo{2},'in',sUo{4}),struct('out',sUo(1),'in',sUo(3)),tl.dom,dU);
        [prog,Bnm] = lpivar(prog,struct('out',dm_in,'in',dm_y),struct('out',{sp_in},'in',{sp_y}),tl.dom,dQ);
        [prog,Cnm] = lpivar(prog,struct('out',sCn{2},'in',sCn{4}),struct('out',sCn(1),'in',sCn(3)),tl.dom,dU);
        [prog,Dnm] = lpivar(prog,struct('out',dm_u,'in',dm_y),struct('out',{sp_u},'in',{sp_y}),tl.dom,dQ);
        % The equalities T'Q = R and T'T U = V
        Tc = Tm'*Tm;
        prog = lpi_eq(prog,Tm'*Qm-Rm);
        prog = lpi_eq(prog,Tc*Um-Vm);
        % The LPI operator Phi, and the coupling [R T'T; T'T V] >= 0
        Dzu_r = on_registry(Dzu,Cnm);
        Phi11 = Qm'*Am + Bnm*Cy;                Phi11 = Phi11 + Phi11';
        Phi13 = Qm'*Bw + Bnm*Dyw;
        Phi14 = Cz' + Cy'*Dnm'*Dzu_r';
        Phi24 = Um'*Cz' + Cnm'*Dzu_r';
        Phi34 = Dzw' + Dyw'*Dnm'*Dzu_r';
        Phi12 = Anm + (Am + Bu*Dnm*Cy)'*Tm;
        Phi22 = Tm'*(Am*Um + Bu*Cnm);       Phi22 = Phi22 + Phi22';
        Phi23 = Tm'*(Bw + Bu*Dnm*Dyw);
        Km = [Phi11,    Phi12,      Phi13,          Phi14;
              Phi12',   Phi22,      Phi23,          Phi24;
              Phi13',   Phi23',     -(gamv*Iw),     Phi34;
              Phi14',   Phi24',     Phi34',         -(gamv*Iz)];
        Cp = [Rm-tl.eye(2,cmar), Tc; Tc', Vm-tl.eye(2,cmar)];   % margin: [R T'T; T'T V] >= cmar*I
        % Km <= 0 and Cp >= 0: the stock slack and an equality, or the slack
        % sized from R
        if strcmp(st.sop.slack,'stock')
            [prog,Nm] = tl.slack(prog,Km);
            [prog,tag] = lpi_eq(prog,Nm+Km,'symmetric');
            [prog,Nc] = tl.slack(prog,-Cp);
            prog = lpi_eq(prog,Nc-Cp,'symmetric');
            li = struct('tag',tag,'degrees',[],'terms',[]);
        else
            o = struct('like',Rm,'dw',st.sop.dw_Q+dw,'margin',st.sop.margin,'cap',tl.capfor(Km));
            [prog,Nm,li] = lpi_ineq(prog,-Km,o);
            o = struct('like',Rm,'dw',st.sop.dw_Q+dw,'margin',st.sop.margin,'cap',tl.capfor(Cp));
            prog = lpi_ineq(prog,Cp,o);
        end
        % The objective gam, none at a fixed gain
        obj = gamv;     if ~isempty(gfix),   obj = [];  end
        aux = struct('obj',obj,'Q',Qm,'U',Um,'An',Anm,'Bn',Bnm,'Cn',Cnm,'Dn',Dnm,'R',Rm,'V',Vm, ...
                     'Km',Km,'Nm',Nm,'li',li,'form','OF');
    end
end
