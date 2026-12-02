# closedLoopPIE in two variables (12/01/2026; for its maintainer; initial coding SS 05/30/2021)

executives/utility_functions/closedLoopPIE.m zeroes the differentiability orders of the closed-loop
PIE in two variables (x_tab(:,5:6) become 0), so PIESIM cannot simulate the closed loop: it stops in
PIESIM_discretize_icf_2D, line 121, with "Index in position 2 exceeds array bounds".

Reproduction: cleaning/private/settings_1116/nd_settings_1130/plates/sim79b.m with the saved gain
plates/sim79_K.mat (the 2-D hinged plate with a controlled input, library example 79). Copying the
plant's x_tab into the closed-loop PIE before PIESIM avoids the error (the simulated response at the
resonance, 0.009935, lies under the certified H-infinity bound 0.0099719). The observer loop
(example 78, plates/sim78.m) has the same defect. Not patched.
