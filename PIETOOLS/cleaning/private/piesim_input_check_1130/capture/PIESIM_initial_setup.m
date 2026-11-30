%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIESIM_initial_setup.m    PIETOOLS 2025
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% This routines performs the following operations:
% 1) Finds time-derivatives of the user-defined boundary inputs and disturbances and
% adds them to the field 'uinput'
% 2) Transforms initial conditions from primary states to fundamental states
% via differentiation
%    (PDE and DDE only: the initial condition of a state differentiable
%    p_x times in x and p_y times in y becomes d^p_x/dx^p_x d^p_y/dy^p_y of
%    it; in 2D the corner values of boundary inputs become separate
%    finite-dimensional inputs, placed first, and the spatial parts of the
%    inputs are differentiated as the states they enter)
% 3) Converts the temporal part of each separable input to a function
% handle of t: a sym in st through matlabFunction, a constant to a
% constant, 2 x m samples [t; w] to a cubic spline, zero outside
% [min(t), max(t)]; a non-separable input stays sym
%
% Input:
% 1) uinput - user-defined boundary inputs and disturbances
%    ('struct' with fields ic, the initial conditions of the primary
%    states (sym in sx, sy); w, u, cells of the temporal parts of the
%    inputs (or of the entire input if not separable); in 2D also
%    wspace, uspace, wsep, usep, w_order, u_order)
% 2) psize - size of the problem
%    ('struct' with fields dim, n0, n, nw, nu; in 2D also nx, ny, x_tab,
%    nw0, nu0)
% 3) PIE - PIE structure of the problem to redefine disturbances due to
% corner values if needed
%    ('struct' with fields w_tab, u_tab, dom)
% 4) type - of class ``char'' - type of the problem: 'PDE', 'DDE' or 'PIE'
%
% Output:
% 1) uinput - temporal derivatives of the user-defined boundary inputs and disturbances are added to the 
% field 'input' - these are needed for temporal integration of PIE equations
%    (fields wdot, udot added; ic, w, u, wspace, uspace, wsep, usep
%    updated)
% 2) psize - can be modified to account for corner values of disturbances
%    (nw, nw0, nu, nu0)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PIETOOLS - PIESIM_initial_setup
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
% For support, contact M. Peet, Arizona State University at mpeet@asu.edu,
% or Y. Peet at ypeet@asu.edu
% Initial coding YP  - 9_18_2021
% YP, MMP, 11/21/2026: Changes since PIETOOLS 2025: new input PIE and output
%   psize; initial conditions read from the single list uinput.ic (ODE
%   states first), not uinput.ic.PDE; the temporal part of a separable input
%   becomes a function handle of t (sym through matlabFunction, constant,
%   or 2 x m samples [t; w] through a cubic spline, zero outside the sample
%   times), a non-separable input stays sym; in 2D, corner values of
%   boundary inputs become finite-dimensional inputs placed first (psize.nw,
%   nw0, nu, nu0 updated) and the spatial parts of the inputs are
%   differentiated as the states they enter.
% MMP, 11/29/2026: the time derivative of an input given as samples [t; w]
%   is the spline of the differentiated coefficients (mkpp, core MATLAB),
%   built once, in place of fnder (Curve Fitting Toolbox), without which a
%   sampled input entering a boundary condition stopped PIESIM.

function [uinput,psize]=PIESIM_initial_setup(uinput,psize,PIE,type)
% Symbolic time and space variables
syms st sx sy sym_array;

sym_array=[sx,sy];

% Account for multiplicity of disturbances
w_tab = subsasgn(repelem(PIE.w_tab, PIE.w_tab(:,2), 1), struct('type','()','subs',{{':',2}}), 1);
u_tab = subsasgn(repelem(PIE.u_tab, PIE.u_tab(:,2), 1), struct('type','()','subs',{{':',2}}), 1);

% Compute initial conditions on the fundamental states from initial
% condition on the primary states and update disturbances to account for corner values and differentiation - 
% - only for PDE and DDE problems

if ~strcmp(type,'PIE') 

if (psize.dim==1)

    % 1D case
ns=sum(psize.n,'all');

psize_aux=[1 psize.n];
nsum=cumsum(psize.n);
nsump1=cumsum(psize_aux);

% Every input is separable in 1D
if (psize.nw>0)
uinput.wsep = cell(size(uinput.w));
uinput.wsep(:)={true};
end

if (psize.nu>0)
uinput.usep = cell(size(uinput.u));
uinput.usep(:)={true};
end


% Degree of smoothness 

 for i=1:length(psize.n)
 p(nsump1(i):nsum(i))=i-1;
 end

     for i=1:ns
      uinput.ic(psize.n0+i) =  diff(uinput.ic(psize.n0+i),sx,p(i));
     end

else

    % 2D case
% Use x_tab rather than psize to determine degree of smoothness
    ns = sum(psize.nx,'all')+sum(psize.ny,'all')+sum(psize.n,'all');

for i=1:ns
    ii=psize.n0+i;
    ic_PDE_xder =  diff(uinput.ic(ii),sx,psize.x_tab(ii,end-1));
    uinput.ic(ii) =  diff(ic_PDE_xder,sy,psize.x_tab(ii,end));
end

% Compare the size of disturbances after PIE conversion to original size
% and renumber if needed

  nw_PDE=psize.nw;
  nw_PIE = sum(w_tab(:,2));
  idx_shift=nw_PIE-nw_PDE;

  if (nw_PIE>nw_PDE)
  uinput.wspace = [cell(1, idx_shift), uinput.wspace];
  uinput.w = [cell(1, idx_shift), uinput.w];
  uinput.wsep = [cell(1, idx_shift), uinput.wsep];
 
  % We also have to fill the first idx_shift rows with the corresponding
  % corner values

  for i=1:idx_shift
  pos_in_reordered_array = find(uinput.w_order == w_tab(i,1)); % w_tab corresponds to original PDE ordering
  idx_parent=pos_in_reordered_array+idx_shift;
  uinput.w{i}=uinput.w{idx_parent};
  uinput.wspace{i}=uinput.wspace{idx_parent};
  uinput.wsep{i}=true; % Corner value is only a function of time (thus separable)
  end
   end % if

  psize.nw=nw_PIE;
  psize.nw0=psize.nw0+idx_shift;

 
% Differentiate disturbances if needed 

for i=1:psize.nw
    if uinput.wsep{i}
        % Differentiate the separated spatial component of disturbance
    w_xder =  diff(uinput.wspace{i},sx,w_tab(i,end-1));
    uinput.wspace{i} =  diff(w_xder,sy,w_tab(i,end));
    else
        % Differentiate the entire non-separable disturbance
    w_xder =  diff(uinput.w{i},sx,w_tab(i,end-1));
    uinput.w{i} =  diff(w_xder,sy,w_tab(i,end));
    end %  if uinput.wsep{i}
end % for i=1:psize.nw

for i=1:idx_shift
    % Do the substitution for corner values
  % If idx is not equal to i, input i must correspond to a corner value
  idx = find(w_tab(:,1)==w_tab(i,1),1,'last');
  % Determine which variables to use for corner values
  is_bval = logical(w_tab(idx,3:4)-w_tab(i,3:4));
  pos_in_reordered_array = find(uinput.w_order == w_tab(i,1)); % w_tab corresponds to original PDE ordering
  idx_parent=pos_in_reordered_array+idx_shift;
  if (uinput.wsep{idx_parent}) % corner value correponds to a separable disturbance
  corner_value=double(subs(uinput.wspace{i},sym_array(is_bval),PIE.dom(is_bval,1)));
  uinput.wspace{i}=[];
  if (length(uinput.w{i})==1)  % sym or constant; else samples [t; w]       % YP, MMP, 11/21/2026
  uinput.w{i}=corner_value*uinput.w{i};
  else
  uinput.w{i}(2,:)=corner_value*uinput.w{i}(2,:);  % row 1: the times       % YP, MMP, 11/21/2026
  end
  else %corner value correponds to a non-separable disturbance
  uinput.w{i}=subs(uinput.w{i},sym_array(is_bval),PIE.dom(is_bval,1));
  end % if (uinput.wsep(idx_parent))
end % i=1:idx_shift


% Dealing with control inputs 

% Compare the size of control inputs after PIE conversion to original size
% and renumber if needed

  nu_PDE=psize.nu;
  nu_PIE = sum(u_tab(:,2));
  idx_shift=nu_PIE-nu_PDE;

  if (nu_PIE>nu_PDE)
  uinput.uspace = [cell(1, idx_shift), uinput.uspace];
  uinput.u = [cell(1, idx_shift), uinput.u];
  uinput.usep = [cell(1, idx_shift), uinput.usep];
 
  % We also have to fill the first idx_shift rows with the corresponding
  % corner values
  for i=1:idx_shift
  pos_in_reordered_array = find(uinput.u_order == u_tab(i,1)); % w_tab corresponds to original PDE ordering
  idx_parent=pos_in_reordered_array+idx_shift;
  uinput.u{i}=uinput.u{idx_parent};
  uinput.uspace{i}=uinput.uspace{idx_parent};
  uinput.usep{i}=true; % Corner value is only a function of time (thus separable)
  end
   end % if

  psize.nu=nu_PIE;
  psize.nu0=psize.nu0+idx_shift;

% Differentiate control inputs if needed 

for i=1:psize.nu
    if uinput.usep{i}
        % Differentiate the separated spatial component of disturbance
    u_xder =  diff(uinput.uspace{i},sx,u_tab(i,end-1));
    uinput.uspace{i} =  diff(u_xder,sy,u_tab(i,end));
    else
        % Differentiate the entire non-separable disturbance
    u_xder =  diff(uinput.u{i},sx,u_tab(i,end-1));
    uinput.u{i} =  diff(u_xder,sy,u_tab(i,end));
    end %  if uinput.usep{i}
end % for i=1:psize.nu


for i=1:idx_shift
    % Do the substitution for corner values
  % If idx is not equal to i, input i must correspond to a corner value
  idx = find(u_tab(:,1)==u_tab(i,1),1,'last');
  % Determine which variables to use for corner values
  is_bval = logical(u_tab(idx,3:4)-u_tab(i,3:4));
  pos_in_reordered_array = find(uinput.u_order == u_tab(i,1)); % w_tab corresponds to original PDE ordering
  idx_parent=pos_in_reordered_array+idx_shift;
  if (uinput.usep{idx_parent}) % corner value correponds to a separable disturbance
  corner_value=double(subs(uinput.uspace{i},sym_array(is_bval),PIE.dom(is_bval,1)));
  uinput.uspace{i}=[];
  if (length(uinput.u{i})==1)  % sym or constant; else samples [t; u]       % YP, MMP, 11/21/2026
  uinput.u{i}=corner_value*uinput.u{i};
  else
  uinput.u{i}(2,:)=corner_value*uinput.u{i}(2,:);  % row 1: the times       % YP, MMP, 11/21/2026
  end
  else %corner value correponds to a non-separable disturbance
  uinput.u{i}=subs(uinput.u{i},sym_array(is_bval),PIE.dom(is_bval,1));
  end % if (uinput.wsep(idx_parent))
end % i=1:idx_shift


end % 2D case

end % if not PIE

assignin('base','CAPTURE_UINPUT',uinput); assignin('base','CAPTURE_PSIZE',psize);  % TEST CAPTURE
% Setup function handles to boundary inputs and their temporal derivatives

 if isfield(uinput,'w')
     for k = 1:numel(uinput.w)
         % Separable disturbances
         if uinput.wsep{k}
         % Symbolic disturbances
        if isa(uinput.w{k}, 'sym')
        uinput.w{k}=matlabFunction(uinput.w{k},'Vars', st);
        uinput.wdot{k}=matlabFunction(diff(uinput.w{k},st),'Vars', st);
        else
            % Double type disturbances of size 1 (constant in time) 
            if (length(uinput.w{k})==1)
                uinput.w{k}=@(t) uinput.w{k};
                uinput.wdot{k}=@(t) 0;
            else
            %  Double type disturbances of size other than 1-
           %   Build a cubic spline from the disturbance data
        pp=spline(uinput.w{k}(1,:),uinput.w{k}(2,:));
        tmin=min(uinput.w{k}(1,:));
        tmax=max(uinput.w{k}(1,:));
        uinput.w{k} = @(t) ppval(pp,t).* (t >= tmin & t<= tmax);
%       uinput.wdot{k} = @(t) ppval(fnder(pp),t).*(t >= tmin & t<= tmax);   % MMP, 11/29/2026 (was)
        % d/dt of the spline pieces; fnder needs the Curve Fitting Toolbox  % MMP, 11/29/2026
        dpp = mkpp(pp.breaks,pp.coefs(:,1:end-1).*(pp.order-1:-1:1));       % MMP, 11/29/2026
        uinput.wdot{k} = @(t) ppval(dpp,t).*(t >= tmin & t<= tmax);         % MMP, 11/29/2026
            end
        end
         else
             % non-separable disturbances, symbolic by default
             % Leave uinput.w, uinput.wdot symbolic
        uinput.wdot{k}=diff(uinput.w{k},st);
         end % uinput.wsep{k}

        end % for k
     end % isfield(uinput,'w')

 if isfield(uinput,'u')
     for k = 1:numel(uinput.u)
         % Separable disturbances
         if uinput.usep{k}
         % Symbolic disturbances
        if isa(uinput.u{k}, 'sym')
        uinput.u{k}=matlabFunction(uinput.u{k},'Vars', st);
        uinput.udot{k}=matlabFunction(diff(uinput.u{k},st),'Vars', st);
        else
            % Double type distubrances of size 1 (constant in time) 
            if (length(uinput.u{k})==1)
                uinput.u{k}=@(t) uinput.u{k};
                uinput.udot{k}=@(t) 0;
            else
            %  Double type disturbances of size other than 1-
           %   Build a cubic spline from the disturbance data
        pp=spline(uinput.u{k}(1,:),uinput.u{k}(2,:));
        tmin=min(uinput.u{k}(1,:));
        tmax=max(uinput.u{k}(1,:));
        uinput.u{k} = @(t) ppval(pp,t).* (t >= tmin & t<= tmax);
%       uinput.udot{k} = @(t) ppval(fnder(pp),t).*(t >= tmin & t<= tmax);   % MMP, 11/29/2026 (was)
        % d/dt of the spline pieces; fnder needs the Curve Fitting Toolbox  % MMP, 11/29/2026
        dpp = mkpp(pp.breaks,pp.coefs(:,1:end-1).*(pp.order-1:-1:1));       % MMP, 11/29/2026
        uinput.udot{k} = @(t) ppval(dpp,t).*(t >= tmin & t<= tmax);         % MMP, 11/29/2026
            end
        end
         else
             % non-separable disturbances, symbolic by default
             % Leave uinput.w, uinput.wdot symbolic
        uinput.udot{k}=diff(uinput.u{k},st);
         end % uinput.wsep{k}

        end % for k
     end % isfield(uinput,'u')