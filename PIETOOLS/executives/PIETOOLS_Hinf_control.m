function [prog,K,gam,P,Z,info] = PIETOOLS_Hinf_control(PIE,settings,form)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% [PROG,K,GAM,P,Z,INFO] = PIETOOLS_HINF_CONTROL(PIE,SETTINGS,FORM)
% [PROG,K,GAM,P,Z,INFO] = PIETOOLS_HINF_CONTROL(PIE,SETTINGS) computes
% a state feedback u = K x for the PIE
%
%       T x_t = A x + B1 w + B2 u,      z = C1 x + D11 w + D12 u
%
% and a bound GAM on the L2 gain from w to z of the closed loop, by the
% LPI, posed on 'dopvar' operators and solved as an SDP that minimizes gam,
%
%   P >= eppos I,  Z free,  CZ = C1*P + D12*Z,  AZ = A*P + B2*Z,
%   [-gam I, D11, CZ*T'; D11', -gam I, B1'; T*CZ', B1, AZ*T' + T*AZ'] <= 0,
%
% (FORM 'P', the default), or with FORM 'Q', the direct dual form, for a
% PIE that is PIE-to-PDE stable but not PDE stable (e.g. a wave):
%   Q free with the shape of T' at sop.deg_Q,  T*Q = Q'*T' >= eppos2 T*T',
%   Z free,  CZ = C1*Q + D12*Z,  AZ = A*Q + B2*Z,
%   [-gam I, D11, CZ; D11', -gam I, B1'; CZ', B1, AZ + AZ'] <= 0,
% with the storage T*Q, and K from K*Q = Z (Q in place of P below; P = Q
% on output).
% Q need not be invertible, so a K with K*Q = Z need not exist: GAM bounds
% the closed loop of the returned K as far as the residual of the fit
% (info.inv) is small; an L2-gain LPI for A + B2*K checks it.
%
% with P a positive operator, Z a free operator, and K the gain of bounded
% degree that minimizes ||Z - K*P||^2, an approximation of Z*P^{-1}. While
% the solver returns UNKNOWN or INFEASIBLE, the program is rebuilt with the
% degree of the negativity slack raised by one, up to settings.sop.max_raise
% times.
% On a box with some |s_k| > 1 the LPI is posed for U*PIE*U', U the
% unitary change of variables onto the unit box, and K, P and Z are
% returned on the domain of the PIE; gam is invariant. The bound is
% printed; a certified result comes with the warning PIETOOLS:uncertain
% when the status is 'inaccurate' or the SDP residual eta of the last pass
% exceeds 1e-6.
%
% INPUT
% - PIE:      'pie_struct' object of a PIE (any number of variables),
%             initialized when its T is not yet an 'opvar' object; T, A,
%             B1, B2, C1, D11 and D12 'opvar' objects; Tw and Tu zero or
%             absent (no disturbance or input at the boundary); K empty (a
%             constraint K x = 0 on the state, e.g. periodic BCs, is an
%             error); its other operators are not used;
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
% - form:     (optional) char, 'P' (default) or 'Q' (above).
%
% OUTPUT
% - prog:     'struct', the solved LPI program;
% - K:        'opvar' object, the feedback gain from x to u ([] when the
%             solver returned no solution);
% - gam:      double, the certified closed-loop bound; with gam_fixed,
%             gam_fixed when certified and Inf otherwise; NaN when the
%             solver returned no value;
% - P, Z:     'opvar' objects, the solved P and Z (in 'Q' P = Q, so that
%             K*P = Z in both forms);
% - info:     'struct' with fields
%               status     char: 'optimal', 'inaccurate', 'infeasible',
%                          'unbounded', 'unknown' or 'residual' (cuADMM,
%                          which decides no feasibility: never certified);
%               certified  logical, true when status is 'optimal' or
%                          'inaccurate';
%               form ('ctrl'), gam, gam_fixed ([] unless fixed), nv;
%               storage_form  char, FORM ('P' or 'Q');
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
%               unitbox    [] when not mapped; else the 'struct' of
%                          EXEC_UNITBOX, whose field PIE is the PIE of
%                          prog, info.K and dual (the unit box).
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

% Default settings; check the PIE
if nargin<2 || isempty(settings),  settings = lpisettings('light'); end
if nargin<3 || isempty(form),   form = 'P';     end
if ~any(strcmp(form,{'P','Q'}))
    error('PIETOOLS_Hinf_control:form','FORM should be ''P'' or ''Q''.');
end
isQ = strcmp(form,'Q');     % the direct dual form (header)
if ~isa(PIE,'pie_struct')
    error('PIETOOLS_Hinf_control:pie','The PIE should be a ''pie_struct'' object.');
end
PIE = exec_pie(PIE);                        % every operator an 'opvar' or 0
% The LPI on the unit box: on a domain away from [0,1] its monomials grow
% with the domain and the SDP certified false inequalities; the outputs
% are mapped back below
[PIE,ub] = exec_unitbox(PIE);
label = 'Hinf_control';
if isQ,     label = [label ' Q'];   end

% Complete the options of the executives and read the tools of the
% dimension of the PIE (storage of P, margins, degrees of Z); boundary
% inputs are errors
st = exec_sop_settings(settings);
tl = exec_tools(PIE,st);    nv = tl.nv;
st.sop = tl.sop;    % the options of this dimension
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
% 'Q': Q at sop.deg_Q ([] = lpi.var.deg), the entry for nv variables
qdeg = st.sop.deg_Q;    if isempty(qdeg),   qdeg = st.lpi.var.deg;  end
if ~iscell(qdeg),   qdeg = {qdeg};  end
qdeg = qdeg{min(nv,end)};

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
    % GETCONTROLLER takes P self-adjoint (it solves P*K' = Z'); in 'Q',
    % K*Q = Z is Q'*K' = Z', so it gets Q' (given Q, it would fit K*Q' = Z)
    Pg = Psol;  
    if isQ  
        Pg = Psol';  
    end
    [Gc,~,iinv] = getController(Pg,Zsol);       K = Gc;
catch ME
    if st.sop.verbose,  fprintf('  [%s] gain extraction: %s\n',label,ME.message);  end
end
% K, P, Z on the domain of the PIE (U' on the output side of each, U on
% the input side)
[K,P,Z,Psol,Zsol,Gc] = exec_unitbox(ub,K,P,Z,Psol,Zsol,Gc);

% Output struct: solver status, slack, SDP shape, dual kernel, and this LPI
info = exec_info(prog,aux,st,label);
info.form = 'ctrl';     info.gam = gam;     info.gam_fixed = gfix;  info.nv = nv;
info.storage_form = form;
info.P = P;     info.Z = Z;     info.Psol = Psol;   info.Zsol = Zsol;   info.K = aux.Km;
info.G = Gc;    info.inv = iinv;
info.unitbox = ub;  % the map; prog, info.K, dual on its PIE (the unit box)
exec_report(info,st,'hinf_cl_control',gam);

    function [prog,aux] = assemble(dw)
        % [PROG,AUX] = ASSEMBLE(DW) builds the synthesis LPI with the slack
        % degree raised by settings.sop.dw_P + DW ('P') or DW ('Q').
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
        if isQ      % 'Q' (header): Q free, shape of T', T*Q self-adjoint
            [prog,Pm] = lpivar(prog,Tm',qdeg);      % Q in place of P below
            prog = lpi_eq(prog,Tm*Pm - Pm'*Tm');
            Rm = 0.5*(Tm*Pm + Pm'*Tm');             % the storage T*Q
            oR = struct('dw',dw,'margin',st.sop.margin,'cap',tl.capfor(Rm));
            prog = lpi_ineq(prog,Rm - min(eppos(min(2,end):end))*(Tm*Tm'),oR);
        else
            [prog,Pm] = tl.storage(prog,Tm,'out');
            if ~all(eppos==0),  Pm = Pm + tl.eye(1,eppos);  end
        end
        [spu,dmu] = opvar_space_list(Bu,'in');
        [spx,dmx] = opvar_space_list(Bu,'out');
        [prog,Zm] = lpivar(prog,struct('out',dmu,'in',dmx),struct('out',{spu},'in',{spx}),tl.dom,tl.zdeg);
        % The LPI operator
        Dzu_r = on_registry(Dzu,Zm);
        CZ = Cz*Pm + Dzu_r*Zm;      AZ = Am*Pm + Bu*Zm;
        if isQ      % 'Q': T is in Q
            Km = [-(gamv*Iz),   Dzw,         CZ;
                   Dzw',        -(gamv*Iw),  Bw';
                   CZ',         Bw,          AZ + AZ'];
        else
        Km = [-(gamv*Iz),   Dzw,         CZ*Tm';
               Dzw',        -(gamv*Iw),  Bw';
               Tm*CZ',      Bw,          AZ*Tm' + Tm*AZ'];
        end
        % Km <= 0: the 'stock' slack and an equality, or the slack sized from P
        if strcmp(st.sop.slack,'stock')
            [prog,Nm] = tl.slack(prog,Km);
            [prog,tag] = lpi_eq(prog,Nm+Km,'symmetric');
            li = struct('tag',tag,'degrees',[],'terms',[]);
        else
            o = struct('like',Pm,'dw',st.sop.dw_P+dw,'margin',st.sop.margin,'cap',tl.capfor(Km));
            % 'Q': the slack from its own support, base raise 0; Pm is Q,
            % not the storage T*Q, so it does not size the slack
            if isQ,     o = rmfield(o,'like');  o.dw = dw;  end
            [prog,Nm,li] = lpi_ineq(prog,-Km,o);
        end
        % The objective gam, none at a fixed gain
        obj = gamv;     if ~isempty(gfix),   obj = [];  end
        aux = struct('obj',obj,'Pm',Pm,'Zm',Zm,'Km',Km,'Nm',Nm,'li',li,'form','ctrl');
    end
end
