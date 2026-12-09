function [prog,R,gam,info] = PIETOOLS_Hinf_gain(PIE,settings,form,gain)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% [PROG,R,GAM,INFO] = PIETOOLS_HINF_GAIN(PIE,SETTINGS,FORM,GAIN)
% computes an upper bound GAM on the L2 gain from w to z of the PIE
%
%       T x_t + Tw w_t = A x + B1 w,      z = C1 x + D11 w,
%
% by a KYP LPI on 'dopvar' operators, solved as an SDP that minimizes gam.
% FORM selects the LPI; R is a positive operator (in 'Q' the generalized
% storage T'*Q), Q a free operator:
%
%   'Q'   R >= 0, T'*Q = R,                                                 % MMP, 12/01/2026 (was)
%         [-gam I, D11', B1'*Q; D11, -gam I, C1; Q'*B1, C1', A'*Q + Q'*A] <= 0; % MMP, 12/01/2026 (was)
%   'Q'   R = (T'*Q + Q'*T)/2 >= 0 with T'*Q = Q'*T, Q free at sop.deg_Q    % MMP, 12/01/2026
%         (the direct form, as PIETOOLS_STABILITY since 11/17/2026),        % MMP, 12/01/2026
%         [-gam I, D11', B1'*Q; D11, -gam I, C1; Q'*B1, C1', A'*Q + Q'*A] <= 0; % MMP, 12/01/2026
%   'Qd'  R >= 0, T*Q = R,                                                  % MMP, 12/01/2026 (was)
%   'Qd'  R = (T*Q + Q'*T')/2 >= 0 with T*Q = Q'*T', Q free at sop.deg_Q,   % MMP, 12/01/2026
%         [-gam I, D11, C1*Q; D11', -gam I, B1'; Q'*C1', B1, Q'*A' + A*Q] <= 0;
%   'P'   R >= eppos I,
%         [K11, D11', K13; D11, -gam I, C1; K13', C1', (R*A)'*T + T'*(R*A)] <= 0,
%         K11 = -gam I + Tw'*R*B1 + B1'*R*Tw,  K13 = (R*B1)'*T + Tw'*R*A;
%   'Pd'  R >= eppos I,
%         [-gam I, D11, C1*R*T'; D11', -gam I, B1'; T*R*C1', B1, T*R*A' + A*R*T'] <= 0.
%
% 'Q', 'Qd' and 'Pd' require Tw = 0; every form is posed in every dimension. % MMP, 11/21/2026
% A form the PIE does not admit is an error, never replaced by another      % MMP, 11/21/2026
% (each form certifies its own bound). In 'Pd', settings without            % MMP, 11/21/2026
% eppos give R the margin 1e-4 on R^n and 1e-6 on the space in every
% variable, 0 on the other spaces. While the solver returns UNKNOWN or
% INFEASIBLE, the program is rebuilt with the degree of the negativity
% slack raised by one, up to settings.sop.max_raise times.
%
% PIEs with an algebraic constraint (K, Kw or Ku with rows, e.g. from
% periodic boundary conditions) are not supported.
% On a box with some |s_k| > 1 the LPI is posed for U*PIE*U', U the         % MMP, 12/06/2026
% unitary change of variables onto the unit box (EXEC_UNITBOX), and R is    % MMP, 12/06/2026
% returned on the domain of the PIE; gam is invariant.                      % MMP, 12/06/2026
%
% INPUT
% - PIE:      'pie_struct' object of a PIE in any number of spatial
%             variables, initialized when its T is not yet an 'opvar'
%             object; T, Tw, A, B1, C1 and D11 'opvar' objects (Tw may be
%             absent), and K, Kw, Ku empty or without rows; its other
%             operators are not used;                                       % MMP, 11/30/2026
% - settings: (optional) 'struct' of LPI settings:
%               lpi.pos   the storage row of R, in every dimension;
%                         settings_2d (optional) the 16-basis 2-D degrees,
%                         in place of lpi.pos in two variables;
%               eppos     the margin of R in the 'P' forms, in every
%                         dimension;
%               sos_opts  solver options;
%               sop       the options of the executives, among them dw_Q
%                         (the degree raise of the slack in the 'Q' forms),
%                         dw_P (in the 'P' forms) and max_raise.
%             Default: the 'light' tier;
% - form:     (optional) char, 'Q' (default), 'Qd', 'P' or 'Pd';
% - gain:     (optional) positive double: solve the feasibility LPI at
%             gam = gain instead of minimizing gam (0 or [] minimizes).
%
% OUTPUT
% - prog:     'struct', the solved LPI program;
% - R:        'opvar' object, the solved positive operator R ([] when the
%             solver returned no solution);
% - gam:      double, the certified bound; with GAIN, GAIN when certified
%             and Inf otherwise; NaN when the solver returned no value;
% - info:     'struct' with fields
%               status     char: 'optimal', 'inaccurate', 'infeasible',
%                          'unbounded', 'unknown' or 'residual' (cuADMM,
%                          which decides no feasibility: never certified);
%               certified  logical, true when status is 'optimal' or
%                          'inaccurate';
%               form, gam, gam_fixed, nv   the LPI posed, the bound, GAIN
%                          ([] if none), the dimension;
%               storage    'opvar' object, the solved R;
%               K, N       'dopvar' objects, the KYP operator and the slack;
%               gain_lb    double, in 1-D with settings.sop.witness the
%                          largest gain of the Legendre discretization of
%                          the PIE over the sampled frequencies (a lower
%                          bound), else NaN; omega its frequency; gap
%                          gam/gain_lb - 1;
%               dual_alignment  double in [0,1], alignment of the dual
%                          kernel with the worst input of that
%                          discretization (NaN if not computed);
%               witness    'struct' of the discretization ([] if none);
%               dw, hist, slack, degrees, terms, shape, dual, dual_norm1
%                          the last raise and the loop history, the slack
%                          mode, its degrees and terms, the size of the SDP,
%                          and the dual kernel of the negativity constraint
%                          with its 1-norm.
%               unitbox    [] when not mapped; else the 'struct' of         % MMP, 12/06/2026
%                          EXEC_UNITBOX, whose field PIE is the PIE of      % MMP, 12/06/2026
%                          prog, K, N and dual (the unit box).              % MMP, 12/06/2026
%
% For support, contact M. Peet, Arizona State University at mpeet@asu.edu

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - PIETOOLS_Hinf_gain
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
% MMP, 11/21/2026: a form the PIE does not admit is an error, where it was
%                replaced by another: with K, 'Qd' and 'Pd' (were 'Q' and
%                'P'); 'Q' with Tw nonzero (was 'P', in the label only):
%                'Q' has no Tw terms, and the duals none for K (with K the
%                dual stability LPI certified unstable PIEs, 11/07). 'Qd' is
%                posed in two or more variables (was replaced by 'Pd'): its
%                code reads the spaces of T. Each form certifies its own
%                bound, so a replacement answered another question
%                (maintainer, 11/21: "there should NEVER be a swap").
%                Help text before: "'Q' is posed as 'P' when Tw is nonzero;
%                'Qd' and 'Pd' require Tw = 0; in two or more variables,
%                'Qd' is posed as 'Pd'. In 'Pd', settings without" and "ker
%                K; 'Qd' and 'Pd' are posed as 'Q' and 'P'."
% DJ, 11/21/2026: Error for a PIE with an algebraic constraint (K, Kw, Ku
%                with rows);
% MMP, 11/30/2026: The error for Tw and B1 both nonzero in two or more
%                variables removed (maintainer, 11/30: "a relic from the old
%                form-specific executives"): the 'P' form adds the Tw terms
%                by composition in every dimension. Measured 11/30: the 1-D
%                heat with a boundary input, 1.3333335 (4/3 exact); the 2-D heat
%                with an L2 boundary input, 0.2731 at light (0.2651 exact, status
%                unknown); record cleaning/private/settings_1116/nd_settings_1130.
% MMP, 12/01/2026: Form 'Q' posed directly, as PIETOOLS_stability since
%                11/17/2026: Q free with the shape of T at sop.deg_Q ([] =
%                lpi.var.deg), T'*Q = Q'*T, R = (T'*Q + Q'*T)/2 >= 0 by a
%                slack sized from its own support, the KYP slack likewise,
%                base raise 0. Replaced (kept as (was)): R from the storage
%                row, Q at the degrees of R and the equality T'*Q = R, which
%                leaves no feasible R in a structured 2-D or 3-D storage: the
%                2-D gain rows of the library (PDE 45, 46, 47, 71) were
%                UNKNOWN in every tier (Sister session, 11/18/2026) and the
%                3-D damped wave UNKNOWN at m 58,776, while the direct form
%                certifies the 2-D twin of the wave (maintainer, 12/01: "a
%                failure of the code and needs to be fixed"); 'Qd' likewise on
%                T' (02:55). 'P',
%                'Pd' unchanged. Help: the 'Q' and 'Qd' lines. Record
%                cleaning/private/settings_1116/nd_settings_1130.
% MMP, 12/06/2026: The LPI is posed on the unit box (EXEC_UNITBOX) and R is
%                mapped back to the domain of the PIE; info.unitbox. Posed
%                on a domain away from [0,1], its monomials let MOSEK return
%                'optimal' with eta <= 1e-7 for bounds below the gain (14
%                of 30 heat equations; 99-100 % below on [5,6], [10,11],
%                [5,10]); on the unit box every bound within 1e-6 of the
%                gain (record cleaning/private/domain_scaling_1203). A PIE
%                on a box within [-1,1]^n is not mapped: no monomial exceeds 1
%                in modulus there, and the map of the DDE boxes [-1,0] cost
%                the library certificates of DDE18 and DDE24.
% DB 12/08/2026: The result message gives the upper bound for the H_inf norm
%   (EXEC_REPORT); the numerical lower bound, frequency, gap and dual
%   alignment are no longer printed, only returned in info, and a warning is
%   issued if the gap is below -1e-3, the solver is 'inaccurate' or eta > 1e-6.

% Default settings, form and fixed gain
if nargin<2 || isempty(settings),  settings = lpisettings('light'); end
if nargin<3 || isempty(form),       form = 'Q';     end
if nargin>=4 && ~isempty(gain) && gain~=0,  settings.sop.gam_fixed = gain;  end
if ~isa(PIE,'pie_struct')
    error('PIETOOLS_Hinf_gain:pie','The PIE should be a ''pie_struct'' object.');
end
PIE = exec_pie(PIE);                        % every operator an 'opvar' or 0
% The LPI on the unit box: on a domain away from [0,1] its monomials grow   % MMP, 12/06/2026
% with the domain and the SDP certified false inequalities; the outputs     % MMP, 12/06/2026
% are mapped back below                                                     % MMP, 12/06/2026
[PIE,ub] = exec_unitbox(PIE);                                               % MMP, 12/06/2026
label = ['Hinf_gain ' form];

% Complete the options of the executives and read the tools of the
% dimension of the PIE (storage of R, margins)
st = exec_sop_settings(settings);
tl = exec_tools(PIE,st);    nv = tl.nv;
st.sop = tl.sop;    % the options of this dimension
Tw0 = (PIE.Tw==0);

% Check the form against the PIE: boundary disturbances                     % MMP, 11/30/2026
% if nv>=2 && ~Tw0 && ~(PIE.B1==0)                                          % MMP, 11/30/2026 (was)
%     error('PIETOOLS_Hinf_gain:TwB','The PIE takes both the input w and its derivative dw/dt; not supported in two or more variables.'); % MMP, 11/30/2026 (was)
% end                                                                       % MMP, 11/30/2026 (was)
% The constraint K x = 0 on the state, if any (empty for most PIEs). The
% % dual forms have no term for it: posed as the primal ones                % MMP, 11/21/2026 (was)
% dual forms have no term for it: an error                                  % MMP, 11/21/2026
Kcon = PIE.K;   hasK = isa(Kcon,'opvar') && size(Kcon,1)>0;
% PIEs with an algebraic constraint (K, Kw, Ku with rows) are not supported
if any(cellfun(@(n) isa(PIE.(n),'opvar') && size(PIE.(n),1)>0,{'K','Kw','Ku'})) % DJ, 11/21/2026
    error('PIETOOLS_Hinf_gain:algebraicConstraint','The H-infinity gain LPI is not supported for PIEs with algebraic constraints.');
end
% A constraint involving the input (Kw nonzero) is not supported; u is zero
if hasK && isa(PIE.Kw,'opvar') && any(cellfun(@(B) ~isempty(B) && any(cellfun(@nnz,B.params(:))),PIE.Kw.C(:)))
    error('PIETOOLS_Hinf_gain:constraintInputs','Algebraic constraints involving inputs are currently not supported.');
end
% if hasK && strcmp(form,'Qd'),   form = 'Q';     end                       % MMP, 11/21/2026 (was)
% if hasK && strcmp(form,'Pd'),   form = 'P';     end                       % MMP, 11/21/2026 (was)
if hasK && any(strcmp(form,{'Qd','Pd'}))                                    % MMP, 11/21/2026
    error('PIETOOLS_Hinf_gain:formK',['PIE.K is nonempty (the state satisfies K x = 0), ', ...
        'for which the dual form ''%s'' has no term; use ''Q'' or ''P''.'],form); % MMP, 11/21/2026
end                                                                         % MMP, 11/21/2026
switch form
    case 'Q'
%       if ~Tw0,    form = 'P';     label = [label ' -> P (Tw ~= 0)'];   end % MMP, 11/21/2026 (was)
        if ~Tw0     % 'Q' has no term for a boundary disturbance: an error  % MMP, 11/21/2026
            error('PIETOOLS_Hinf_gain:formTw',['PIE.Tw is nonzero (a disturbance at the boundary), ', ...
                'for which form ''Q'' has no term; use ''P''.']);           % MMP, 11/21/2026
        end                                                                 % MMP, 11/21/2026
    case {'Qd','Pd'}
        if ~Tw0
            error('PIETOOLS_Hinf_gain:Tw','The dual LPIs cannot be solved for systems with disturbances at the boundary.');
        end
%       if strcmp(form,'Qd') && nv>=2,  form = 'Pd';    end     % no N-D Qd form % MMP, 11/21/2026 (was)
        % 'Qd' is posed in every dimension: its code reads the spaces of T  % MMP, 11/21/2026
    case 'P'
    otherwise
        error('PIETOOLS_Hinf_gain:form','FORM should be ''Q'', ''Qd'', ''P'' or ''Pd''.');
end
coercive = any(strcmp(form,{'P','Pd'}));

% Degree raise of the slack and the fixed gain, if any
dwbase = st.sop.dw_Q;   if coercive,    dwbase = st.sop.dw_P;   end
% The direct 'Q' form: slacks sized from their own support, base raise 0,   % MMP, 12/01/2026
% Q at sop.deg_Q ([] = lpi.var.deg), as PIETOOLS_stability (header)         % MMP, 12/01/2026
if ~coercive,   dwbase = 0;     end     % 'Q', 'Qd'                          % MMP, 12/01/2026
qdeg = st.sop.deg_Q;    if isempty(qdeg),   qdeg = st.lpi.var.deg;  end     % MMP, 12/01/2026
if ~iscell(qdeg),   qdeg = {qdeg};  end                                     % MMP, 12/01/2026
qdeg = qdeg{min(nv,end)};                                                   % MMP, 12/01/2026
gfix = [];  if isfield(st.sop,'gam_fixed') && ~isempty(st.sop.gam_fixed) && st.sop.gam_fixed~=0,    gfix = st.sop.gam_fixed;    end

% The PIE operators, 'opvar' objects, and the identities on w and z
Tm = PIE.T;     Am = PIE.A;
Bw = PIE.B1;    Cz = PIE.C1;    Dzw = PIE.D11;
Iw = tl.ident(PIE.B1,2);    Iz = tl.ident(PIE.C1,1);
Twm = [];   if ~Tw0,    Twm = PIE.Tw;    end

% Margin of R: eppos I in the 'P' forms in every dimension (in 'Pd' without
% settings eppos: 1e-4 on R^n, 1e-6 on the space in every variable, 0
% between, over the 2^nv variable subsets)
e = [];
if coercive
    e = tl.eppos;
    if strcmp(form,'Pd') && tl.eppos_default
        e = zeros(2^nv,1);  e(1) = 1e-4;    e(end) = 1e-6;  % [1e-4;0;0;1e-6] in 2-D
    end
end

% Build and solve, raising the slack degree while the solver returns
% UNKNOWN or INFEASIBLE
[prog,aux] = lpi_solve_loop(@assemble,st,label);
cl = aux.classify;
certified = any(strcmp(cl.status,{'optimal','inaccurate'}));
if isempty(gfix),   gam = cl.obj;
elseif certified,   gam = gfix;
else,               gam = Inf;
end

% The solved R, as an 'opvar'
Rsol = [];  R = [];
try
    Rsol = getsol_lpivar(prog,aux.Rm);
    R = Rsol;
catch
    R = Rsol;
end
% R on the domain of the PIE, U'*R*U                                        % MMP, 12/06/2026
[R,Rsol] = exec_unitbox(ub,R,Rsol);                                         % MMP, 12/06/2026

% Output struct: solver status, slack, SDP shape, dual kernel, and this LPI
info = exec_info(prog,aux,st,label);
info.form = form;   info.gam = gam;  info.gam_fixed = gfix;   info.nv = nv;
info.storage = Rsol;    info.K = aux.Km;    info.N = aux.Nm;
info.unitbox = ub;  % the map; prog, K, N, dual on its PIE (the unit box)   % MMP, 12/06/2026

% Numerical witness (1-D): the gain of the discretized PIE, a lower bound
info.witness = [];  info.gain_lb = NaN;     info.omega = NaN;   info.gap = NaN;     info.dual_alignment = NaN;
if st.sop.witness && nv==1
    % In 'Q' and 'P', with the dual kernel and its block of w: the
    % alignment of the dual with the worst input
    if any(strcmp(form,{'Q','P'})),     Wt = pie_witness(PIE,'gain',st.sop,info.dual,aux.wblk);
    else,                               Wt = pie_witness(PIE,'gain',st.sop);
    end
    info.witness = Wt;
    if Wt.ok
        info.gain_lb = Wt.gain;     info.omega = Wt.omega;  info.dual_alignment = Wt.dual_alignment;
        if ~isnan(gam) && Wt.gain>0,    info.gap = gam/Wt.gain - 1;     end
    end
end
% Result message; the witness only enters as a warning when the numerical % DB, 12/08/2026
% gain exceeds the certified bound                                          % DB, 12/08/2026
exec_report(info,st,'hinf',gam,~isnan(info.gap) && info.gap<-1e-3);         % DB, 12/08/2026

    function [prog,aux] = assemble(dw)
        % [PROG,AUX] = ASSEMBLE(DW) builds the KYP LPI of FORM with the
        % slack degree raised by DWBASE + DW.
        % INPUT  dw:    nonnegative integer, the raise of this pass.
        % OUTPUT prog:  'struct', the LPI program;
        %        aux:   'struct' with fields obj (the 'dpvar' gam, [] at a
        %               fixed gain), Rm ('dopvar' R), Km (the KYP
        %               operator), Nm (the slack), li (the info of the
        %               slack), wblk (the block of K that w enters), form.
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
        % The positive operator R, with its margin
%       [prog,Rm] = tl.storage(prog,Tm,'out');                              % MMP, 12/01/2026 (was)
%       if ~isempty(e) && ~all(e==0),   Rm = Rm + tl.eye(1,e);     end      % MMP, 12/01/2026 (was)
        if coercive                 % the direct forms build R from Q      % MMP, 12/01/2026
            [prog,Rm] = tl.storage(prog,Tm,'out');                          % MMP, 12/01/2026
            if ~isempty(e) && ~all(e==0),   Rm = Rm + tl.eye(1,e);     end  % MMP, 12/01/2026
        end                                                                 % MMP, 12/01/2026
        % The KYP operator of FORM
        switch form
            case 'Q'
%               [sp,dm] = opvar_space_list(Tm,'out');                       % MMP, 12/01/2026 (was)
%               [prog,Qm] = lpivar(prog,dm,sp,tl.dom,get_lpivar_degs(Rm));  % MMP, 12/01/2026 (was)
%               prog = lpi_eq(prog,Tm'*Qm-Rm);                              % MMP, 12/01/2026 (was)
                % The direct form (header): Q free with the shape of T at   % MMP, 12/01/2026
                % deg_Q, T'*Q self-adjoint, R = (T'*Q + Q'*T)/2 >= 0 by a slack % MMP, 12/01/2026
                % sized from its own support. Replaced: R from the storage row % MMP, 12/01/2026
                % and the equality T'*Q = R, which leaves no feasible R in a % MMP, 12/01/2026
                % structured 2-D or 3-D storage (the 2-D gain rows and the 3-D % MMP, 12/01/2026
                % wave UNKNOWN; the stability form failed S3 the same way)  % MMP, 12/01/2026
                [prog,Qm] = lpivar(prog,Tm,qdeg);          % Q, shape of T  % MMP, 12/01/2026
                prog = lpi_eq(prog,Tm'*Qm - Qm'*Tm);       % self-adjoint   % MMP, 12/01/2026
                Rm = 0.5*(Tm'*Qm + Qm'*Tm);                % the storage T'*Q % MMP, 12/01/2026
                oR = struct('dw',dwbase+dw,'margin',st.sop.margin, ...      % MMP, 12/01/2026
                            'cap',tl.capfor(Rm));                           % MMP, 12/01/2026
                prog = lpi_ineq(prog,Rm,oR);               % R >= 0, own support % MMP, 12/01/2026
                % The state block, with K'*Z + Z'*K if K is given
                X33 = Am'*Qm + Qm'*Am;
                if hasK,    [prog,X33] = exec_kmult(prog,X33,Kcon,Tm,tl.dom,Rm);    end
                Km = [-(gamv*Iw),   Dzw',       Bw'*Qm;
                       Dzw,         -(gamv*Iz), Cz;
                       Qm'*Bw,      Cz',        X33];
                wblk = 1;
            case 'Qd'
                % R = T*Q; the dual KYP operator
%               [sp,dm] = opvar_space_list(Tm,'out');                       % MMP, 12/01/2026 (was)
%               [prog,Qm] = lpivar(prog,dm,sp,tl.dom,get_lpivar_degs(Rm));  % MMP, 12/01/2026 (was)
%               prog = lpi_eq(prog,Tm*Qm-Rm);                               % MMP, 12/01/2026 (was)
                % The direct form on T' (header): Q free with the shape of  % MMP, 12/01/2026
                % T' at deg_Q, T*Q self-adjoint, R = (T*Q + Q'*T')/2 >= 0 by a % MMP, 12/01/2026
                % slack sized from its own support                          % MMP, 12/01/2026
                [prog,Qm] = lpivar(prog,Tm',qdeg);                          % MMP, 12/01/2026
                prog = lpi_eq(prog,Tm*Qm - Qm'*Tm');                        % MMP, 12/01/2026
                Rm = 0.5*(Tm*Qm + Qm'*Tm');                                 % MMP, 12/01/2026
                oR = struct('dw',dwbase+dw,'margin',st.sop.margin, ...      % MMP, 12/01/2026
                            'cap',tl.capfor(Rm));                           % MMP, 12/01/2026
                prog = lpi_ineq(prog,Rm,oR);                                % MMP, 12/01/2026
                Km = [-(gamv*Iz),   Dzw,        Cz*Qm;
                       Dzw',        -(gamv*Iw), Bw';
                       Qm'*Cz',     Bw,         Qm'*Am' + Am*Qm];
                wblk = 2;
            case 'P'
                % R in place of Q, with the terms of Tw
                PB = Rm*Bw;     PA = Rm*Am;
                K11 = -(gamv*Iw);   K13 = PB'*Tm;   K31 = Tm'*PB;
                if ~Tw0         % the terms of the boundary disturbance
                    X = Twm'*PB;
                    K11 = on_registry(K11,X) + X + PB'*Twm;
                    K13 = K13 + Twm'*PA;    K31 = K31 + PA'*Twm;
                end
                % The state block, with K'*Z + Z'*K if K is given
                X33 = PA'*Tm + Tm'*PA;
                if hasK,    [prog,X33] = exec_kmult(prog,X33,Kcon,Tm,tl.dom,Rm);    end
                Km = [K11,      Dzw',       K13;
                      Dzw,      -(gamv*Iz), Cz;
                      K31,      Cz',        X33];
                wblk = 1;
            case 'Pd'
                CP = Cz*Rm;     AP = Am*Rm;
                Km = [-(gamv*Iz),   Dzw,        CP*Tm';
                       Dzw',        -(gamv*Iw), Bw';
                       Tm*CP',      Bw,         Tm*AP' + AP*Tm'];
                wblk = 2;
        end
        % K <= 0: the 'stock' slack and an equality, or the slack sized from R
        if strcmp(st.sop.slack,'stock')
            [prog,Nm] = tl.slack(prog,Km);
            [prog,tag] = lpi_eq(prog,Nm+Km,'symmetric');
            li = struct('tag',tag,'degrees',[],'terms',[]);
        else
            o = struct('like',Rm,'dw',dwbase+dw,'margin',st.sop.margin,'cap',tl.capfor(Km));
            if ~coercive,   o = rmfield(o,'like');  end     % 'Q', 'Qd'     % MMP, 12/01/2026
            [prog,Nm,li] = lpi_ineq(prog,-Km,o);
        end
        % The objective gam, none at a fixed gain
        obj = gamv;     if ~isempty(gfix),   obj = [];  end
        aux = struct('obj',obj,'Rm',Rm,'Km',Km,'Nm',Nm,'li',li,'wblk',wblk,'form',form);
    end
end
