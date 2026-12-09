function [prog,K,gam,P,Z,info] = PIETOOLS_Hinf_control(PIE,settings,form)  % MMP, 12/01/2026
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% [PROG,K,GAM,P,Z,INFO] = PIETOOLS_HINF_CONTROL(PIE,SETTINGS,FORM)          % MMP, 12/01/2026
% [PROG,K,GAM,P,Z,INFO] = PIETOOLS_HINF_CONTROL(PIE,SETTINGS) computes
% a state feedback u = K x for the PIE                                      % MMP, 11/30/2026
%
%       T x_t = A x + B1 w + B2 u,      z = C1 x + D11 w + D12 u
%
% and a bound GAM on the L2 gain from w to z of the closed loop, by the
% LPI, posed on 'dopvar' operators and solved as an SDP that minimizes gam,
%
%   P >= eppos I,  Z free,  CZ = C1*P + D12*Z,  AZ = A*P + B2*Z,
%   [-gam I, D11, CZ*T'; D11', -gam I, B1'; T*CZ', B1, AZ*T' + T*AZ'] <= 0,
%
% (FORM 'P', the default), or with FORM 'Q', the direct dual form, for a    % MMP, 12/01/2026
% PIE that is PIE-to-PDE stable but not PDE stable (e.g. a wave):           % MMP, 12/01/2026
%   Q free with the shape of T' at sop.deg_Q,  T*Q = Q'*T' >= eppos2 T*T',  % MMP, 12/01/2026
%   Z free,  CZ = C1*Q + D12*Z,  AZ = A*Q + B2*Z,                           % MMP, 12/01/2026
%   [-gam I, D11, CZ; D11', -gam I, B1'; CZ', B1, AZ + AZ'] <= 0,           % MMP, 12/01/2026
% the storage T*Q of PIETOOLS_STABILITY 'Qd', and K from K*Q = Z (Q in      % MMP, 12/01/2026
% place of P below; P = Q on output).                                       % MMP, 12/01/2026
% Q need not be invertible, so a K with K*Q = Z need not exist: GAM bounds  % MMP, 12/01/2026
% the closed loop of the returned K as far as the residual of the fit       % MMP, 12/01/2026
% (info.inv) is small; PIETOOLS_Hinf_gain 'Q' on A + B2*K checks it.        % MMP, 12/01/2026
%
% with P a positive operator, Z a free operator, and K the gain of bounded
% degree that minimizes ||Z - K*P||^2, an approximation of Z*P^{-1}. While
% the solver returns UNKNOWN or INFEASIBLE, the program is rebuilt with the
% degree of the negativity slack raised by one, up to settings.sop.max_raise
% times.
% On a box with some |s_k| > 1 the LPI is posed for U*PIE*U', U the         % MMP, 12/06/2026
% unitary change of variables onto the unit box (EXEC_UNITBOX), and K, P    % MMP, 12/06/2026
% and Z are returned on the domain of the PIE; gam is invariant.            % MMP, 12/06/2026
%
% INPUT
% - PIE:      'pie_struct' object of a PIE (any number of variables),       % MMP, 11/30/2026
%             initialized when its T is not yet an 'opvar' object; T, A,
%             B1, B2, C1, D11 and D12 'opvar' objects; Tw and Tu zero or
%             absent (no disturbance or input at the boundary); K empty (a
%             constraint K x = 0 on the state, e.g. periodic BCs, is an
%             error); its other operators are not used;                     % MMP, 11/30/2026
% - settings: (optional) 'struct' of LPI settings:
%               lpi.pos   the storage row of P;
%               lpi.var   field deg, a 1x3 'cell': deg{1} the degrees of Z;
%               eppos     the margin of P on every space (eppos2, when
%                         set, the margin on L2);
%               sos_opts  solver options;
%               sop       the options of the executives, among them dw_P,
%                         the degree raise of the slack, max_raise, and
%                         gam_fixed (a positive double: solve the
%                         feasibility LPI at gam = gam_fixed).
%             Default: the 'light' tier.
% - form:     (optional) char, 'P' (default) or 'Q' (above).                % MMP, 12/01/2026
%
% OUTPUT
% - prog:     'struct', the solved LPI program;
% - K:        'opvar' object, the feedback gain from x to u ([] when the
%             solver returned no solution);
% - gam:      double, the certified closed-loop bound; with gam_fixed,
%             gam_fixed when certified and Inf otherwise; NaN when the
%             solver returned no value;
% - P, Z:     'opvar' objects, the solved P and Z (in 'Q' P = Q, so that    % MMP, 12/01/2026
%             K*P = Z in both forms);                                       % MMP, 12/01/2026
% - info:     'struct' with fields
%               status     char: 'optimal', 'inaccurate', 'infeasible',
%                          'unbounded', 'unknown' or 'residual' (cuADMM,
%                          which decides no feasibility: never certified);
%               certified  logical, true when status is 'optimal' or
%                          'inaccurate';
%               form ('ctrl'), gam, gam_fixed ([] unless fixed), nv;
%               storage_form  char, FORM ('P' or 'Q');                      % MMP, 12/01/2026
%               P, Z       'opvar' objects, as the outputs; Psol, Zsol the
%                          same objects;
%               K          'dopvar' object, the LPI operator;
%               G          'opvar' object, the gain K; inv  'struct', the
%                          diagnostics of the computation of K (output INFO
%                          of GETCONTROLLER, method 'qp': the field qp;
%                          no inverse of P is formed);
%               dw, hist, slack, degrees, terms, shape, dual, dual_norm1
%                          the last raise and the loop history, the slack
%                          mode, its degrees and terms, the size of the SDP,
%                          and the dual kernel of the negativity constraint
%                          with its 1-norm.
%               unitbox    [] when not mapped; else the 'struct' of         % MMP, 12/06/2026
%                          EXEC_UNITBOX, whose field PIE is the PIE of      % MMP, 12/06/2026
%                          prog, info.K and dual (the unit box).            % MMP, 12/06/2026
%
% For support, contact M. Peet, Arizona State University at mpeet@asu.edu

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - PIETOOLS_Hinf_control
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
%                (maintainer, 11/30): the LPI, the storage, the slack and
%                GETCONTROLLER (method 'qp') are N-D, so K is extracted in
%                every dimension. Measured: 1-D identical to before; 2-D
%                built and solved.
% MMP, 12/01/2026: Form 'Q' (maintainer, 12/01: "integrate the prototypes
%                as Q forms"): the direct dual form, for PIEs that are
%                PIE-to-PDE stable only (as PIETOOLS_Hinf_estimator 'Q').
%                Q free with the shape of T' at sop.deg_Q, T*Q = Q'*T' >=
%                eppos2 T*T' (the storage of PIETOOLS_stability 'Qd'), Z =
%                K*Q, no T in the KYP blocks, the slack from its own
%                support, base raise 0; Q = P*T', Z = Z_P*T' is the 'P'
%                LPI. K by GETCONTROLLER(Q',Z): GETCONTROLLER takes its
%                operator self-adjoint, and given Q fits K*Q' = Z (the
%                prototype: residual 1.7 on the 1-D damped wave, closed loop
%                0.7 % above the bound). New input FORM ('P' default); P = Q
%                on output; info.storage_form. 'P' unchanged: gam, K, P, Z
%                and the SDP shape identical to the bit (2 1-D plants; the
%                2-D plate controller, example 79, 765,035 variables).
%                Damped wave, light, u through s(1-s): 1-D 0.152027 ('P':
%                unknown), residual of K*Q = Z 2e-4, the closed loop
%                certifies 0.152097 by PIETOOLS_Hinf_gain 'Q'. Record
%                cleaning/private/settings_1116/nd_settings_1130.
% MMP, 12/06/2026: The LPI is posed on the unit box (EXEC_UNITBOX), and K,
%                P, Z (info.P, Z, Psol, Zsol, G) are mapped back to the
%                domain of the PIE; info.unitbox. On a domain away from
%                [0,1] the monomials of the LPI let MOSEK certify false
%                stability and gain LPIs (record
%                cleaning/private/domain_scaling_1203). A PIE
%                on a box within [-1,1]^n is not mapped: no monomial exceeds 1
%                in modulus there, and the map of the DDE boxes [-1,0] cost
%                the library certificates of DDE18 and DDE24.
% DB 12/08/2026: The result message gives the upper bound for the closed-loop
%   H_inf norm with the controller (EXEC_REPORT), with a warning if the
%   solver is 'inaccurate' or eta > 1e-6.

% Default settings; check the PIE
if nargin<2 || isempty(settings),  settings = lpisettings('light'); end
if nargin<3 || isempty(form),   form = 'P';     end                         % MMP, 12/01/2026
if ~any(strcmp(form,{'P','Q'}))                                             % MMP, 12/01/2026
    error('PIETOOLS_Hinf_control:form','FORM should be ''P'' or ''Q''.');   % MMP, 12/01/2026
end                                                                         % MMP, 12/01/2026
isQ = strcmp(form,'Q');     % the direct dual form (header)                 % MMP, 12/01/2026
if ~isa(PIE,'pie_struct')
    error('PIETOOLS_Hinf_control:pie','The PIE should be a ''pie_struct'' object.');
end
PIE = exec_pie(PIE);                        % every operator an 'opvar' or 0
% The LPI on the unit box: on a domain away from [0,1] its monomials grow   % MMP, 12/06/2026
% with the domain and the SDP certified false inequalities; the outputs     % MMP, 12/06/2026
% are mapped back below                                                     % MMP, 12/06/2026
[PIE,ub] = exec_unitbox(PIE);                                               % MMP, 12/06/2026
label = 'Hinf_control';
if isQ,     label = [label ' Q'];   end                                     % MMP, 12/01/2026

% Complete the options of the executives and read the tools of the
% dimension of the PIE (storage of P, margins, degrees of Z); boundary      % MMP, 11/30/2026
% inputs are errors                                                         % MMP, 11/30/2026
st = exec_sop_settings(settings);
tl = exec_tools(PIE,st);    nv = tl.nv;
st.sop = tl.sop;    % the options of this dimension
% if nv>=2,   error('PIETOOLS_Hinf_control:dim2','Optimal control of PIEs in two or more variables is currently not supported.');   end % MMP, 11/30/2026 (was)
if ~(PIE.Tw==0) || ~(PIE.Tu==0)
    error('PIETOOLS_Hinf_control:Tw','The LPI cannot be solved for systems with disturbances or inputs at the boundary.');
end
% A constraint K x = 0 on the state (e.g. periodic BCs) cannot be imposed
% in this dual LPI, and a dual LPI without it is not sufficient
if isa(PIE.K,'opvar') && size(PIE.K,1)>0
    error('PIETOOLS_Hinf_control:K','PIEs with an algebraic constraint K are not supported.');
end
% Margins of P, and the fixed gain, if any
eppos = tl.eppos;
gfix = [];  if isfield(st.sop,'gam_fixed') && ~isempty(st.sop.gam_fixed) && st.sop.gam_fixed~=0,    gfix = st.sop.gam_fixed;    end
% 'Q': Q at sop.deg_Q ([] = lpi.var.deg), the entry for nv variables        % MMP, 12/01/2026
qdeg = st.sop.deg_Q;    if isempty(qdeg),   qdeg = st.lpi.var.deg;  end     % MMP, 12/01/2026
if ~iscell(qdeg),   qdeg = {qdeg};  end                                     % MMP, 12/01/2026
qdeg = qdeg{min(nv,end)};                                                   % MMP, 12/01/2026

% The PIE operators, 'opvar' objects, and the identities on w and z
Tm = PIE.T;     Am = PIE.A;
Bw = PIE.B1;    Cz = PIE.C1;    Dzw = PIE.D11;
Bu = PIE.B2;    Dzu = PIE.D12;
Iw = tl.ident(PIE.B1,2);    Iz = tl.ident(PIE.C1,1);

% Build and solve, raising the slack degree while the solver returns
% UNKNOWN or INFEASIBLE
[prog,aux] = lpi_solve_loop(@assemble,st,label);
cl = aux.classify;
certified = any(strcmp(cl.status,{'optimal','inaccurate'}));
if isempty(gfix),   gam = cl.obj;
elseif certified,   gam = gfix;
else,               gam = Inf;
end

% The solved P and Z, as 'opvar' objects, and the gain K, an approximation
% of Z*P^{-1}
K = [];     P = [];     Z = [];     Psol = [];  Zsol = [];  Gc = [];    iinv = [];
try
    Psol = getsol_lpivar(prog,aux.Pm);  Zsol = getsol_lpivar(prog,aux.Zm);
    % K of bounded degree minimizing ||Z - K*P||^2
    P = Psol;      Z = Zsol;
%   [Gc,~,iinv] = getController(Psol,Zsol);     K = Gc;                     % MMP, 12/01/2026 (was)
    % GETCONTROLLER takes P self-adjoint (it solves P*K' = Z'); in 'Q',     % MMP, 12/01/2026
    % K*Q = Z is Q'*K' = Z', so it gets Q' (given Q, it fits K*Q' = Z:      % MMP, 12/01/2026
    % relative residual 1.7 on the 1-D damped wave, against 2e-4)           % MMP, 12/01/2026
    Pg = Psol;  if isQ,     Pg = Psol';     end                             % MMP, 12/01/2026
    [Gc,~,iinv] = getController(Pg,Zsol);       K = Gc;                     % MMP, 12/01/2026
catch ME
    if st.sop.verbose,  fprintf('  [%s] gain extraction: %s\n',label,ME.message);  end
end
% K, P, Z on the domain of the PIE (U' on the output side of each, U on     % MMP, 12/06/2026
% the input side)                                                           % MMP, 12/06/2026
[K,P,Z,Psol,Zsol,Gc] = exec_unitbox(ub,K,P,Z,Psol,Zsol,Gc);                 % MMP, 12/06/2026

% Output struct: solver status, slack, SDP shape, dual kernel, and this LPI
info = exec_info(prog,aux,st,label);
info.form = 'ctrl';     info.gam = gam;     info.gam_fixed = gfix;  info.nv = nv;
info.storage_form = form;                                                   % MMP, 12/01/2026
info.P = P;     info.Z = Z;     info.Psol = Psol;   info.Zsol = Zsol;   info.K = aux.Km;
info.G = Gc;    info.inv = iinv;
info.unitbox = ub;  % the map; prog, info.K, dual on its PIE (the unit box) % MMP, 12/06/2026
exec_report(info,st,'hinf_cl_control',gam);   % DB, 12/08/2026

    function [prog,aux] = assemble(dw)
        % [PROG,AUX] = ASSEMBLE(DW) builds the synthesis LPI with the slack
        % degree raised by settings.sop.dw_P + DW.
        % INPUT  dw:    nonnegative integer, the raise of this pass.
        % OUTPUT prog:  'struct', the LPI program;
        %        aux:   'struct' with fields obj (the 'dpvar' gam, [] at a
        %               fixed gain), Pm, Zm ('dopvar' P and Z), Km (the LPI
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
        % P >= eppos I, and Z free from the state to u
%       [prog,Pm] = tl.storage(prog,Tm,'out');                              % MMP, 12/01/2026 (was)
%       if ~all(eppos==0),  Pm = Pm + tl.eye(1,eppos);  end                 % MMP, 12/01/2026 (was)
        if isQ      % 'Q' (header): Q free, shape of T', T*Q self-adjoint   % MMP, 12/01/2026
            [prog,Pm] = lpivar(prog,Tm',qdeg);      % Q in place of P below % MMP, 12/01/2026
            prog = lpi_eq(prog,Tm*Pm - Pm'*Tm');                            % MMP, 12/01/2026
            Rm = 0.5*(Tm*Pm + Pm'*Tm');             % the storage T*Q       % MMP, 12/01/2026
            oR = struct('dw',dw,'margin',st.sop.margin,'cap',tl.capfor(Rm)); % MMP, 12/01/2026
            prog = lpi_ineq(prog,Rm - min(eppos(min(2,end):end))*(Tm*Tm'),oR); % MMP, 12/01/2026
        else                                                                % MMP, 12/01/2026
            [prog,Pm] = tl.storage(prog,Tm,'out');                          % MMP, 12/01/2026
            if ~all(eppos==0),  Pm = Pm + tl.eye(1,eppos);  end             % MMP, 12/01/2026
        end                                                                 % MMP, 12/01/2026
        [spu,dmu] = opvar_space_list(Bu,'in');
        [spx,dmx] = opvar_space_list(Bu,'out');
        [prog,Zm] = lpivar(prog,struct('out',dmu,'in',dmx),struct('out',{spu},'in',{spx}),tl.dom,tl.zdeg);
        % The LPI operator
        Dzu_r = on_registry(Dzu,Zm);
        CZ = Cz*Pm + Dzu_r*Zm;      AZ = Am*Pm + Bu*Zm;
        if isQ      % 'Q': T is in Q                                        % MMP, 12/01/2026
            Km = [-(gamv*Iz),   Dzw,         CZ;                            % MMP, 12/01/2026
                   Dzw',        -(gamv*Iw),  Bw';                           % MMP, 12/01/2026
                   CZ',         Bw,          AZ + AZ'];                     % MMP, 12/01/2026
        else                                                                % MMP, 12/01/2026
        Km = [-(gamv*Iz),   Dzw,         CZ*Tm';
               Dzw',        -(gamv*Iw),  Bw';
               Tm*CZ',      Bw,          AZ*Tm' + Tm*AZ'];
        end                                                                 % MMP, 12/01/2026
        % Km <= 0: the 'stock' slack and an equality, or the slack sized from P
        if strcmp(st.sop.slack,'stock')
            [prog,Nm] = tl.slack(prog,Km);
            [prog,tag] = lpi_eq(prog,Nm+Km,'symmetric');
            li = struct('tag',tag,'degrees',[],'terms',[]);
        else
            o = struct('like',Pm,'dw',st.sop.dw_P+dw,'margin',st.sop.margin,'cap',tl.capfor(Km));
            % 'Q': the slack from its own support, base raise 0 (as         % MMP, 12/01/2026
            % PIETOOLS_Hinf_gain 'Q'); Q is no storage to size it like      % MMP, 12/01/2026
            if isQ,     o = rmfield(o,'like');  o.dw = dw;  end             % MMP, 12/01/2026
            [prog,Nm,li] = lpi_ineq(prog,-Km,o);
        end
        % The objective gam, none at a fixed gain
        obj = gamv;     if ~isempty(gfix),   obj = [];  end
        aux = struct('obj',obj,'Pm',Pm,'Zm',Zm,'Km',Km,'Nm',Nm,'li',li,'form','ctrl');
    end
end
