function [prog,L,gam,P,Z,info] = PIETOOLS_Hinf_estimator(PIE,settings,gain,form)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% [PROG,L,GAM,P,Z,INFO] = PIETOOLS_HINF_ESTIMATOR(PIE,SETTINGS,GAIN)
% [PROG,L,GAM,P,Z,INFO] = PIETOOLS_HINF_ESTIMATOR(PIE,SETTINGS,GAIN,FORM)
% [PROG,L,GAM,P,Z,INFO] = PIETOOLS_HINF_ESTIMATOR(PIE,SETTINGS,FORM)
% computes an observer gain L for the PIE
%
%       T x_t + Tw w_t = A x + B1 w,   z = C1 x + D11 w,   y = C2 x + D21 w
%
% and a bound GAM on the L2 gain from w to the estimation error of z, by
% the LPI, posed on 'dopvar' operators and solved as an SDP that minimizes
% gam,
%
%   P >= eppos I,  Z free,  PB = P*B1 + Z*D21,  PA = P*A + Z*C2,
%   [K11, -D11', K13; -D11, -gam I, C1; K13', C1', PA'*T + T'*PA] <= 0,
%   K11 = -gam I + Tw'*PB + PB'*Tw,  K13 = -PB'*T - Tw'*PA,
%
% (FORM 'P', the default), or with FORM 'Q', the direct form, for a PIE
% that is PIE-to-PDE stable but not PDE stable (e.g. a wave), Tw = 0:
%   Q free with the shape of T at sop.deg_Q,  T'*Q = Q'*T >= eppos2 T'*T,
%   Z free,  PB = Q'*B1 + Z*D21,  PA = Q'*A + Z*C2,
%   [-gam I, -D11', -PB'; -D11, -gam I, C1; -PB, C1', PA + PA'] <= 0,
% with the storage T'*Q, and L from Q'*L = Z (Q' in place of P below;
% P = Q' on output).
% Q need not be invertible, so an L with Q'*L = Z need not exist: GAM
% bounds the error gain of the returned L as far as the residual of the
% fit (info.inv) is small; an L2-gain LPI for A + L*C2 checks it.
%
% with P a positive operator, Z a free operator, and L the gain of bounded
% degree that minimizes ||P*L - Z||^2, an approximation of P^{-1}*Z (in two
% or more variables, should that computation fail, L = P^{-1}*Z for a
% separable P). While the solver returns UNKNOWN or INFEASIBLE, the
% program is rebuilt with the degree of the negativity slack raised by
% one, up to settings.sop.max_raise times. PIEs with an algebraic
% constraint (K, Kw or Ku with rows, e.g. from periodic boundary
% conditions) are not supported.
% On a box with some |s_k| > 1 the LPI is posed for U*PIE*U', U the
% unitary change of variables onto the unit box, and L, P and Z are
% returned on the domain of the PIE; gam is invariant. The bound is
% printed; a certified result comes with the warning PIETOOLS:uncertain
% when the status is 'inaccurate' or the SDP residual eta of the last pass
% exceeds 1e-6.
%
% INPUT
% - PIE:      'pie_struct' object of a PIE in any number of spatial
%             variables, initialized when its T is not yet an 'opvar'
%             object; T, Tw, A, B1, C1, D11, C2 and D21 'opvar' objects (Tw
%             may be absent), and K, Kw, Ku empty or without rows; its
%             other operators are not used; C2 with at least one row (a
%             sensed output), else an error;
% - settings: (optional) 'struct' of LPI settings:
%               lpi.pos   the storage row of P, in every dimension;
%               lpi.var   field deg, a 1x3 'cell': deg{min(nv,3)} the
%                         degrees of Z for a PIE in nv variables;
%               settings_2d  (optional) the 16-basis 2-D degrees of P and of
%                         Z (the largest entry of Zop_deg), in place of
%                         lpi.pos and lpi.var in two variables;
%               eppos     the margin of P on every space, in every
%                         dimension;
%               sos_opts  solver options;
%               sop       the options of the executives, among them dw_P,
%                         the degree raise of the slack, max_raise and
%                         gam_fixed (as GAIN).
%             Default: the 'light' tier;
% - gain:     (optional) positive double: solve the feasibility LPI at
%             gam = gain instead of minimizing gam (0 or [] minimizes).
% - form:     (optional) char, 'P' (default) or 'Q' (above); a char third
%             input is FORM, with no GAIN.
%
% OUTPUT
% - prog:     'struct', the solved LPI program;
% - L:        'opvar' object, the observer gain from
%             y to the state ([] when the solver returned no solution or
%             the gain extraction failed);
% - gam:      double, the certified bound; with GAIN, GAIN when certified and
%             Inf otherwise; NaN when the solver returned no value;
% - P, Z:     'opvar' objects, the solved P and Z (in 'Q' P = Q', so that
%             P*L = Z in both forms);
% - info:     'struct' with fields
%               status     char: 'optimal', 'inaccurate', 'infeasible',
%                          'unbounded', 'unknown' or 'residual' (cuADMM,
%                          which decides no feasibility: never certified);
%               certified  logical, true when status is 'optimal' or
%                          'inaccurate';
%               form ('est'), gam, gam_fixed, nv;
%               storage_form  char, FORM ('P' or 'Q');
%               P, Z       as the outputs; Psol, Zsol the same objects;
%               K          'dopvar' object, the LPI operator;
%               G          'opvar' object, the gain L; inv  'struct', the
%                          diagnostics of the computation of L (output INFO
%                          of GETOBSERVER: for the method 'qp' the field
%                          qp, no inverse of P being formed; for the 2-D
%                          fallback 'inv' the data of the inverse);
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
% PIETOOLS - PIETOOLS_Hinf_estimator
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

% Default settings and fixed gain; check the PIE
if nargin<2 || isempty(settings),  settings = lpisettings('light'); end
if nargin==3 && ischar(gain),   form = gain;    gain = [];  end   % (PIE,settings,form)
if ~exist('form','var') || isempty(form),   form = 'P';     end
if ~any(strcmp(form,{'P','Q'}))
    error('PIETOOLS_Hinf_estimator:form','FORM should be ''P'' or ''Q''.');
end
isQ = strcmp(form,'Q');     % the direct form (header)
if nargin>=3 && ~isempty(gain) && gain~=0,  settings.sop.gam_fixed = gain;  end
if ~isa(PIE,'pie_struct')
    error('PIETOOLS_Hinf_estimator:pie','The PIE should be a ''pie_struct'' object.');
end
PIE = exec_pie(PIE);                        % every operator an 'opvar' or 0
% The LPI on the unit box: on a domain away from [0,1] its monomials grow
% with the domain and the SDP certified false inequalities; the outputs
% are mapped back below
[PIE,ub] = exec_unitbox(PIE);
label = 'Hinf_estimator';
if isQ,     label = [label ' Q'];   end

% Complete the options of the executives and read the tools of the
% dimension of the PIE (storage of P, margins, degrees of Z)
st = exec_sop_settings(settings);
tl = exec_tools(PIE,st);    nv = tl.nv;
st.sop = tl.sop;    % the options of this dimension
Tw0 = (PIE.Tw==0);
gfix = [];  if isfield(st.sop,'gam_fixed') && ~isempty(st.sop.gam_fixed) && st.sop.gam_fixed~=0,    gfix = st.sop.gam_fixed;    end
eppos = tl.eppos;
% 'Q': no Tw terms; Q at sop.deg_Q ([] = lpi.var.deg), the entry for nv
% variables
if isQ && ~Tw0
    error('PIETOOLS_Hinf_estimator:formTw','Form ''Q'' requires Tw = 0 (no disturbance at the boundary); use ''P''.');
end
qdeg = st.sop.deg_Q;    if isempty(qdeg),   qdeg = st.lpi.var.deg;  end
if ~iscell(qdeg),   qdeg = {qdeg};  end
qdeg = qdeg{min(nv,end)};

% The PIE operators, 'opvar' objects, and the identities on w and z
Tm = PIE.T;     Am = PIE.A;
% The constraint K x = 0 on the state, if any (empty for most PIEs)
Kcon = PIE.K;   hasK = isa(Kcon,'opvar') && size(Kcon,1)>0;
% PIEs with an algebraic constraint (K, Kw, Ku with rows) are not supported
if any(cellfun(@(n) isa(PIE.(n),'opvar') && size(PIE.(n),1)>0,{'K','Kw','Ku'}))
    error('PIETOOLS_Hinf_estimator:algebraicConstraint','The H-infinity estimator synthesis LPI is not supported for PIEs with algebraic constraints.');
end
% A constraint involving the input (Kw nonzero) is not supported; u is zero
if hasK && isa(PIE.Kw,'opvar') && any(cellfun(@(B) ~isempty(B) && any(cellfun(@nnz,B.params(:))),PIE.Kw.C(:)))
    error('PIETOOLS_Hinf_estimator:constraintInputs','Algebraic constraints involving inputs are currently not supported.');
end
Bw = PIE.B1;    Cz = PIE.C1;    Dzw = PIE.D11;
Cy = PIE.C2;    Dyw = PIE.D21;
% No sensed output y (C2 without rows): no estimation is possible
if size(Cy,1)==0
    error('PIETOOLS_Hinf_estimator:noOutput','The PIE has no sensed outputs (C2 has no rows); estimation is not possible.');
end
Iw = tl.ident(PIE.B1,2);    Iz = tl.ident(PIE.C1,1);
Twm = [];   if ~Tw0,    Twm = PIE.Tw;    end

% Build and solve, raising the slack degree while the solver returns
% UNKNOWN or INFEASIBLE
[prog,aux] = lpi_solve_loop(@assemble,st,label);
cl = aux.classify;
certified = any(strcmp(cl.status,{'optimal','inaccurate'}));
if isempty(gfix),   gam = cl.obj;
elseif certified,   gam = gfix;
else,               gam = Inf;
end

% The solved P and Z, as 'opvar' objects, and the gain L, an approximation
% of P^{-1}*Z, in every dimension
L = [];     P = [];     Z = [];     Psol = [];  Zsol = [];  Gc = [];    iinv = [];
try
    Psol = getsol_lpivar(prog,aux.Pm);  Zsol = getsol_lpivar(prog,aux.Zm);
    % L of bounded degree minimizing ||P*L - Z||^2 (in 'Q' aux.Pm is Q',
    % so Q'*L = Z; 'qp' forms (P*X)'*(P*X), P need not be self-adjoint)
    P = Psol;      Z = Zsol;
    if nv==1,   [Gc,~,iinv] = getObserver(Psol,Zsol);   L = Gc;
    else
        % Two or more variables: the gain of the default method 'qp'
        % (N-D); after an error, the other method, 'inv' (the inverse of a
        % separable P)
        try
            [Gc,~,iinv] = getObserver(Psol,Zsol);
        catch ME2
            if st.sop.verbose,  fprintf('  [%s] gain extraction: %s; inverse (inv).\n',label,ME2.message);  end
            [Gc,~,iinv] = getObserver(Psol,Zsol,struct('method','inv'));
        end
        L = Gc;
    end
catch ME
    if st.sop.verbose,  fprintf('  [%s] gain extraction: %s\n',label,ME.message);  end
end
% L, P, Z on the domain of the PIE (U' on the output side of each, U on
% the input side)
[L,P,Z,Psol,Zsol,Gc] = exec_unitbox(ub,L,P,Z,Psol,Zsol,Gc);

% Output struct: solver status, slack, SDP shape, dual kernel, and this LPI
info = exec_info(prog,aux,st,label);
info.form = 'est';      info.gam = gam;     info.gam_fixed = gfix;  info.nv = nv;
info.storage_form = form;
info.P = P;     info.Z = Z;     info.Psol = Psol;   info.Zsol = Zsol;   info.K = aux.Km;
info.G = Gc;    info.inv = iinv;
info.unitbox = ub;  % the map; prog, info.K, dual on its PIE (the unit box)
exec_report(info,st,'hinf_cl_estimator',gam);

    function [prog,aux] = assemble(dw)
        % [PROG,AUX] = ASSEMBLE(DW) builds the estimator LPI with the slack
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
        % P >= eppos I, and Z free from y to the state
        if isQ      % 'Q' (header): Q free, shape of T, T'*Q self-adjoint
            [prog,Qm] = lpivar(prog,Tm,qdeg);
            prog = lpi_eq(prog,Tm'*Qm - Qm'*Tm);
            Rm = 0.5*(Tm'*Qm + Qm'*Tm);             % the storage T'*Q
            oR = struct('dw',dw,'margin',st.sop.margin,'cap',tl.capfor(Rm));
            prog = lpi_ineq(prog,Rm - min(eppos(min(2,end):end))*(Tm'*Tm),oR);
            Pm = Qm';       % Q' in place of P: PB = Q'*B1 + Z*D21, PA = Q'*A + Z*C2
        else
            [prog,Pm] = tl.storage(prog,Tm,'out');
            if ~all(eppos==0),  Pm = Pm + tl.eye(1,eppos);  end
        end
        [spx,dmx] = opvar_space_list(Cy,'in');
        [spy,dmy] = opvar_space_list(Cy,'out');
        [prog,Zm] = lpivar(prog,struct('out',dmx,'in',dmy),struct('out',{spx},'in',{spy}),tl.dom,tl.zdeg);
        % The LPI operator, with the terms of a boundary disturbance
        Dyw_r = on_registry(Dyw,Zm);
        PB = Pm*Bw + Zm*Dyw_r;      PA = Pm*Am + Zm*Cy;
        K11 = -(gamv*Iw);
        if isQ,     K13 = -PB';         K31 = -PB;          % 'Q': T is in Q
        else,       K13 = -PB'*Tm;      K31 = -Tm'*PB;      end
        if ~Tw0
            X   = Twm'*PB;
            K11 = on_registry(K11,X) + X + PB'*Twm;
            K13 = K13 - Twm'*PA;    K31 = K31 - PA'*Twm;
        end
        % The state block, with K'*Z_K + Z_K'*K if K is given
        if isQ,     X33 = PA + PA';                         % 'Q': T is in Q
        else,       X33 = PA'*Tm + Tm'*PA;      end
        if hasK,    [prog,X33] = exec_kmult(prog,X33,Kcon,Tm,tl.dom,Pm);    end
        Km = [K11,      -Dzw',       K13;
              -Dzw,     -(gamv*Iz),  Cz;
              K31,      Cz',         X33];
        % Km <= 0: the 'stock' slack and an equality, or the slack sized from P
        if strcmp(st.sop.slack,'stock')
            [prog,Nm] = tl.slack(prog,Km);
            [prog,tag] = lpi_eq(prog,Nm+Km,'symmetric');
            li = struct('tag',tag,'degrees',[],'terms',[]);
        else
            o = struct('like',Pm,'dw',st.sop.dw_P+dw,'margin',st.sop.margin,'cap',tl.capfor(Km));
            % 'Q': the slack from its own support, base raise 0; Pm is Q',
            % not the storage T'*Q, so it does not size the slack
            if isQ,     o = rmfield(o,'like');  o.dw = dw;  end
            [prog,Nm,li] = lpi_ineq(prog,-Km,o);
        end
        % The objective gam, none at a fixed gain
        obj = gamv;     if ~isempty(gfix),   obj = [];  end
        aux = struct('obj',obj,'Pm',Pm,'Zm',Zm,'Km',Km,'Nm',Nm,'li',li,'form','est');
    end
end
