# Items for Declan (converter, parser), found 11/30/2026

1. `converters/internal/BVP/compose_Tmaps.m` line 156: inputs in boundary conditions are refused
   when a direction is rank deficient (Neumann at both ends): "The boundary conditions have
   inputs, but the directions s2 are rank deficient; inputs in the boundary conditions are only
   supported if all directions are admissible." Plant: x_t = Lap x + w on [0,1]^2, x(0,s2) = w,
   x_s1(1,s2) = 0, x_s2 = 0 at s2 = 0 and 1 (probe_guard2, 11/30). The 1-D twin converts.
2. A finite-dimensional input in a 2-D Dirichlet condition is dropped silently: x_t = Lap x on
   [0,1]^2, x(0,s2) = w with w = pde_var('in',1), x(1,s2) = 0, x(s1,0) = x(s1,1) = 0, z = int x
   converts to a PIE with Tw = 0 and B1 = 0 (probe_guard3, 11/30); with w also distributed only
   the distributed term survives (certified gain 0.035167 at light = the distributed gain 0.035144,
   not 0.285143 with the boundary term). The 1-D twin keeps the boundary input (Tw and B1
   nonzero, gain 1.3333335 against 4/3). To be checked by Declan whether a finite-dimensional
   boundary input in 2-D is meant to need a spatial dependence on the boundary variable; if so an
   error, not a silent drop. (The guard check uses an L2 boundary input w2(s2), probe_guard4.)
