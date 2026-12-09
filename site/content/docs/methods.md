+++
title = "Methods"
description = "How pipegrid computes pressures, mass flows and temperatures, with the sources."
weight = 30
+++

A solve has four steps:

1. **Validation.** Every problem of the network is collected and reported at once.
2. **Islands.** The parts connected through pipes, open valves and pumps are found. A part
   with a fixed pressure (a feed or a plant) is solved; a part without one is unsupplied,
   which is an error only if something in it draws or delivers water.
3. **Coupling.** Fluid properties and consumer flows from the current temperatures, then
   pressures and flows, then temperatures, until no temperature changes by more than the
   tolerance.
4. **Checks.** Temperatures in the fluid's range, absolute pressures above zero, every
   consumer's supply above its return temperature.

Every loop has an iteration limit. Reaching it is an error that names the stage, the
iteration and the residual; a result is never a best effort.

## Friction

The Darcy friction factor covers every Reynolds number, continuous with continuous slope:

- **Laminar**, Re ≤ 2000: f = 64/Re (Hagen–Poiseuille).
- **Turbulent**, Re ≥ 2320, the critical Reynolds number of pipe flow (Schiller 1922): the
  Colebrook–White equation with Colebrook's constants 3.71 and 2.51 (Colebrook 1939),
  solved to machine precision by Clamond's method (Clamond 2009).
- **In between:** a cubic Hermite blend of f·Re that matches value and slope at both ends.

The solver works with f·Re rather than f: the pressure drop is then linear in the flow in
the laminar range, its derivative stays positive at zero flow, and zero flows need no special
case (Elhay & Simpson 2011). Minor losses add ζ·ρv²/2.

## Pressures and flows

Each branch (pipe, open valve, pump) obeys `R(ṁ) + ρg(z_to − z_from) = p_from − p_to`,
each junction the mass balance. pipegrid solves this with the **Global Gradient Algorithm**
(Todini & Pilati 1988; Todini & Rossman 2013): Newton's method with the flows eliminated,
one sparse symmetric positive definite system per iteration.

- **Exact line search.** The solution minimises the network's convex content (Collins et al.
  1978). Along each Newton direction the step is the root of the content's derivative, so
  every step descends and no damping factor has to be chosen (after Elhay et al. 2016).
- **Ideal connections.** Open valves without loss and zero-length pipes have no resistance;
  their junctions are merged into one pressure unknown instead of entering the matrix with an
  infinite or arbitrary conductance. Two fixed pressures joined this way are reported as
  infeasible.
- **Increment form.** The linear system is solved for the pressure correction, whose
  right-hand side vanishes at the solution, so stiff branches do not cancel large terms.
- **Convergence in pressure units.** The largest branch residual and the pressure correction
  each junction's remaining mass imbalance calls for must both be within the tolerance
  (1 mPa by default).

Sparse matrices are ordered by approximate minimum degree (Amestoy, Davis & Duff 1996) and
factorised by left-looking LU (Gilbert & Peierls 1988), the combination KLU uses (Davis &
Palamadai Natarajan 2010), with the ordering computed once per solve.

## Temperatures

For fixed flows, temperatures follow from one sparse linear system:

- **Along a pipe** with heat-loss coefficient U′ per metre and surroundings at `T_a`,
  `T_out = T_a + (T_in − T_a)·exp(−U′L / (ṁ c_p))`, exact for constant properties along the
  pipe (Frederiksen & Werner 2013, ch. 5).
- **At a junction** the inflows mix at constant enthalpy. Enthalpy is linearised around the
  previous temperatures; at the coupling's fixed point the mixing conserves energy exactly,
  so plant heat equals consumer heat plus pipe losses.
- **Consumers** draw their heat demand: with a temperature drop or return temperature the
  mass flow follows from the enthalpy difference; with a mass flow the return temperature does.
- **Stagnant water.** A junction nothing flows into has, in steady state, reached its
  surroundings: it takes the mean ambient temperature of its pipes.

## Water

Density, viscosity and heat capacity of liquid water from 0 °C to 150 °C follow Popiel &
Wojtkowiak (1998). A temperature outside that range is an error, never an extrapolation.

## Sources

- Amestoy, P.R., Davis, T.A. & Duff, I.S. (1996). An approximate minimum degree ordering
  algorithm. SIAM J. Matrix Anal. Appl. 17(4):886–905.
- Clamond, D. (2009). Efficient resolution of the Colebrook equation. Ind. Eng. Chem. Res.
  48(7):3665–3671. doi:10.1021/ie801626g
- Colebrook, C.F. (1939). Turbulent flow in pipes, with particular reference to the
  transition region between the smooth and rough pipe laws. J. Inst. Civ. Eng. 11(4):133–156.
  doi:10.1680/ijoti.1939.13150
- Collins, M., Cooper, L., Helgason, R., Kennington, J. & LeBlanc, L. (1978). Solving the
  pipe network analysis problem using optimization techniques. Management Science
  24(7):747–760. doi:10.1287/mnsc.24.7.747
- Davis, T.A. & Palamadai Natarajan, E. (2010). Algorithm 907: KLU, a direct sparse solver
  for circuit simulation problems. ACM TOMS 37(3).
- Elhay, S. & Simpson, A.R. (2011). Dealing with zero flows in solving the nonlinear equations
  for water distribution systems. J. Hydraul. Eng. 137(10):1216–1224.
  doi:10.1061/(ASCE)HY.1943-7900.0000411
- Elhay, S., Piller, O., Deuerlein, J. & Simpson, A.R. (2016). A robust, rapidly convergent
  method that solves the water distribution equations for pressure-dependent models.
  J. Water Resour. Plann. Manage. 142(2):04015047. doi:10.1061/(ASCE)WR.1943-5452.0000578
- Frederiksen, S. & Werner, S. (2013). District Heating and Cooling. Studentlitteratur.
- Gilbert, J.R. & Peierls, T. (1988). Sparse partial pivoting in time proportional to
  arithmetic operations. SIAM J. Sci. Stat. Comput. 9(5):862–874.
- Popiel, C.O. & Wojtkowiak, J. (1998). Simple formulas for thermophysical properties of
  liquid water for heat transfer calculations (from 0 °C to 150 °C). Heat Transfer
  Engineering 19(3):87–101. doi:10.1080/01457639808939929
- Schiller, L. (1922). Untersuchungen über laminare und turbulente Strömung.
  Forschungsarbeiten auf dem Gebiete des Ingenieurwesens 248. VDI-Verlag.
- Todini, E. & Pilati, S. (1988). A gradient algorithm for the analysis of pipe networks. In
  Coulbeck & Orr (eds.), Computer Applications in Water Supply, Vol. 1, pp. 1–20.
- Todini, E. & Rossman, L.A. (2013). Unified framework for deriving simultaneous equation
  algorithms for water distribution networks. J. Hydraul. Eng. 139(5):511–526.
  doi:10.1061/(ASCE)HY.1943-7900.0000703
