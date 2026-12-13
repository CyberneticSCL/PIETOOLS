# PIETOOLS
PIETOOLS is a free MATLAB toolbox for manipulating Partial Integral (PI) operators, simulating PDE and Partial Integral Equation (PIE) solutions, 
and solving Linear PI Inequalities (LPIs) which are convex optimization problems involving PI variables and PI constraints. 

PIETOOLS can be used to:
- define PI operators acting on functions of any number of spatial variables
- declare PI operator variables (positive semidefinite or indefinite)
- add operator inequality constraints
- solve LPI optimization problems
- compute the constants of functional inequalities (Poincare, trace, Hardy, operator norms, eigenvalue bounds) as solutions of LPIs
- pose SOS programs for nonlinear PDEs and PIEs (PIESOS)
- numerically simulate PDE, DDE, and PIE solutions in one and two spatial variables (PIESIM).
	
The interface is inspired by YALMIP and the program structure is based on that used by SOSTOOLS. By default the LPIs are solved using MOSEK if it is installed, and SeDuMi otherwise; the field `sos_opts.solver` of the settings also accepts `sdpt3` and `sdpnalplus`.

## Requirements
- MATLAB: tested with R2025b on Windows 11 and Linux.
- An SDP solver: MOSEK (tested with MOSEK 11) or SeDuMi (tested with SeDuMi 1.3). The script PIETOOLS/pietools_update.m installs SeDuMi; MOSEK needs its own installation and licence.
- Symbolic Math Toolbox: needed by PIESIM, and therefore by the PIESIM example libraries, the simulation step of PIETOOLS_PDE.m, and DEMO1, DEMO5, DEMO6, DEMO7, DEMO9 and DEMO13. Declaration, conversion, LPIs and the executives need no other MATLAB toolbox.
- Memory: LPIs in two and three spatial variables can need tens of GB.

For more information on installation and use refer to the documentation in PIETOOLS/PIETOOLS_documentation/, and demos in PIETOOLS/PIETOOLS_demos/. The entry scripts PIETOOLS/PIETOOLS_PDE.m, PIETOOLS_DDE.m, PIETOOLS_DDF.m and PIETOOLS_FI.m open the example libraries in PIETOOLS/PIETOOLS_examples/: ODE-PDE systems, delay systems, and functional inequalities.
