+++
title = "Solver methods"
description = "How pipegrid computes pressure, flow, heat losses and temperature, with sources for the equations."
weight = 30
+++

A solve has four steps:

1. **Validation.** Every problem of the network is collected and reported at once.
2. **Islands.** The parts connected through pipes, open valves and pumps are found. A part
   with a fixed pressure (a feed or a plant) is solved; a part without one is unsupplied,
   which is an error only if something in it draws or delivers water.
3. **Coupling.** Fluid properties and consumer flows from the current temperatures, then
   pressures and flows, then temperatures. The stopping test uses the largest temperature
   change and the mismatch in return-controlled flow expressed in kelvin. For shrinking
   changes with ratio r, the estimated remaining change is the latest change times
   r/(1 − r) (Kreyszig 1978, §5.1). The observed ratio cannot prove contraction.
   Both the change and estimate must meet the tolerance (0.1 mK by default). When
   return control can redistribute flow between paths, the preceding change must
   also meet it.
4. **Checks.** Temperatures in the fluid's range, absolute pressures above zero, every
   consumer's supply above its return temperature.

A gas network has no temperature stage: its coupling updates the compressibility and the
mean pressures until the pressures are within the pressure tolerance of the fixed point
(see [Gas](#gas)).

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
each junction the mass balance. Pressures are gauge pressures relative to the atmosphere at
each junction's height above sea level, by the ISO 2533 standard atmosphere (101 325 Pa at
sea level, 12.0 Pa less per metre near it); between two heights the air column is
subtracted from the liquid's. pipegrid solves this with the **Global Gradient Algorithm**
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
factorised by left-looking LU (Gilbert & Peierls 1988) with threshold partial pivoting that
prefers the diagonal (Duff, Erisman & Reid 2017, §5.2.3), the combination KLU uses (Davis &
Palamadai Natarajan 2010). The ordering is computed once per solve, and once per batch while
the network's structure stays the same.

## How do I check the heat balance?

For a liquid, `summary.heat_residual()` in Rust or `summary["heat_residual_kw"]`
in Python reports the heat surplus. A positive value means more heat entered
than was accounted for by demand and losses.

`residual = plant heat + net boundary heat − consumer heat − pipe losses`

Net boundary heat (`boundary_heat` in Rust, `boundary_heat_kw` in Python)
counts the enthalpy carried in by feeds and sources and subtracts withdrawals.
A feed taking water out uses the local mixed temperature. A closed circuit has
zero boundary heat. The balance excludes pump work and storage. Use it as a
numerical check, independent of the pressure and temperature stopping criteria.
See [Yan 2022, §5.2](https://pressbooks.bccampus.ca/thermo1/chapter/5-2-steady-flow-and-transient-flow/).

## Temperatures

For fixed flows, temperatures follow from one sparse linear system:

- **Along a pipe** with heat-loss coefficient U′ per metre and surroundings at `T_a`,
  `T_out = T_a + (T_in − T_a)·exp(−U′L / (ṁ c_p))`, exact for constant properties along the
  pipe (Frederiksen & Werner 2013, ch. 5).
- **At a junction** the inflows mix at constant enthalpy. Enthalpy is linearised around the
  previous temperatures. At the coupling's fixed point the mixing conserves enthalpy.
- **Consumers** draw their heat demand: with a temperature drop or return temperature the
  mass flow follows from the enthalpy difference; with a mass flow the return temperature does.
  At low load a consumer returning at a fixed temperature draws more the colder its supply,
  and its supply cools the more slowly it draws; its flow takes the secant step of the
  coupling update on the logarithm of the flow (Wegstein 1958), so the loop converges where
  the plain update oscillates.
- **Stagnant water.** A junction nothing flows into has, in steady state, reached its
  surroundings: it takes the mean ambient temperature of its pipes.

## Batches

By default, a [batch](@/docs/time-series.md) solves the scenarios in fixed blocks of 64, spread over the
cores. The first scenario of a block starts cold; each further one starts from the flows
and temperatures of the scenario before (a warm start, as in extended-period simulation;
Rossman 2000, ch. 12) when the same branches are active, and reuses the scenario before's
matrix structure and ordering when it is built from the same inputs. A warm start that
fails is retried cold; after a failed scenario the next starts cold. The blocks fix where
every scenario starts, so the results do not depend on the number of threads, bit for bit.

Independent scenarios start cold and omit the previous search hint. Their work
can be divided into smaller blocks without changing numerical results.

## Supply temperature

[The lowest supply temperature](@/docs/supply-temperature.md) of a scenario is a root search
on the plants' supply temperature: first the smallest temperature margin (supply reaching a
consumer less its requirement), then the smallest pressure margin above that root. Each is
bracketed and closed by regula falsi with the Illinois modification (Dowell & Jarratt 1971).
With fixed flows a consumer's supply is affine in the plant temperature (the pipe solution
above), so the first estimate usually lands within the tolerance. Every estimate is solved
half a tolerance above, and when it serves, one tolerance below: the answer is a converged
solve that serves every consumer next to one a tolerance lower that does not. The lower trial stays within the search interval. A global minimum assumes
that service persists at higher temperatures. The previous answer can accelerate a search
within a block. Target changes and fixed-return controls can require more trials.

## Same bits everywhere

Results are equal bit for bit on every platform: x86-64 and ARM, Linux, macOS and Windows,
and WebAssembly, checked by digests of whole solves in CI. Exponentials, logarithms and
powers come from `libm` (musl's library, from Sun's fdlibm), not the platform's, whose
last bits differ between systems (Gladman et al. 2024); square roots and the four operations
are correctly rounded everywhere (IEEE 754-2019). The linear algebra uses no fused
multiply-add and no processor-specific code paths.

## Water

Density, viscosity and heat capacity of liquid water from 0 °C to 150 °C follow Popiel &
Wojtkowiak (1998). A temperature outside that range is an error, never an extrapolation.

## Gas

Gas flows isothermally at the network's ground temperature. With the compressibility Z
taken at a pipe's mean pressure, the momentum balance integrates to
`p_from² − p_to² = (λL/D + ζ)·ṁ|ṁ|/(2A²ρ*)` with `ρ* = M/(2ZRT)` (Osiadacz 1987, ch. 2;
Menon 2005, ch. 2): the liquid law in the squared absolute pressure, with ρ* in place of ρ.
The global gradient algorithm, its line search and its convexity carry over unchanged. The
mean pressure is `p_m = ⅔(p₁ + p₂ − p₁p₂/(p₁ + p₂))`, the weight of the gas column
`2·p_m·ρ_m·g·Δz`, the first order of `dP/dz = −2pρg`. A fixed-point loop updates Z, p_m and
ρ_m from the pressures, bounded like the temperature coupling; the hydraulic tolerance in
squared pressure is 2·p_min times the pressure tolerance, so that every pressure is resolved
to it.

The compressibility of a real gas is the virial equation truncated after the second
coefficient, `Z = 1 + B·p/(RT)`, with B from Abbott's correlation
`B·p_c/(R·T_c) = 0.083 − 0.422/T_r^1.6 + ω·(0.139 − 0.172/T_r^4.2)` (Smith, Van Ness &
Abbott 2005, §3.7), valid to 30 bar. Hydrogen uses the quantum-corrected effective critical
constants of Gunn, Chueh & Prausnitz (1966). Against the NIST reference equations, Z is
within 0.1 % for methane and 0.4 % for hydrogen from 1 to 31 bar at 0 to 30 °C. See
[Gas networks](@/docs/gas.md).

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
- Dowell, M. & Jarratt, P. (1971). A modified regula falsi method for computing the root of
  an equation. BIT 11(2):168–174. doi:10.1007/BF01934364
- Duff, I.S., Erisman, A.M. & Reid, J.K. (2017). Direct Methods for Sparse Matrices, 2nd ed.
  Oxford University Press. §5.2.3, threshold pivoting.
- Elhay, S. & Simpson, A.R. (2011). Dealing with zero flows in solving the nonlinear equations
  for water distribution systems. J. Hydraul. Eng. 137(10):1216–1224.
  doi:10.1061/(ASCE)HY.1943-7900.0000411
- Elhay, S., Piller, O., Deuerlein, J. & Simpson, A.R. (2016). A robust, rapidly convergent
  method that solves the water distribution equations for pressure-dependent models.
  J. Water Resour. Plann. Manage. 142(2):04015047. doi:10.1061/(ASCE)WR.1943-5452.0000578
- Frederiksen, S. & Werner, S. (2013). District Heating and Cooling. Studentlitteratur.
- Gilbert, J.R. & Peierls, T. (1988). Sparse partial pivoting in time proportional to
  arithmetic operations. SIAM J. Sci. Stat. Comput. 9(5):862–874.
- Gladman, B., Innocente, V., Mather, J. & Zimmermann, P. (2024). Accuracy of mathematical
  functions in single, double, double extended, and quadruple precision. HAL hal-03141101.
- Gunn, R.D., Chueh, P.L. & Prausnitz, J.M. (1966). Prediction of thermodynamic properties of
  dense gas mixtures containing one or more of the quantum gases. AIChE Journal
  12(5):937–941. doi:10.1002/aic.690120518
- IEEE 754-2019. Standard for Floating-Point Arithmetic. §5.4.1.
- ISO 2533:1975. Standard Atmosphere. International Organization for Standardization.
- Kreyszig, E. (1978). Introductory Functional Analysis with Applications. Wiley. §5.1,
  Banach fixed point theorem.
- Lemmon, E.W., McLinden, M.O. & Friend, D.G. Thermophysical Properties of Fluid Systems.
  NIST Chemistry WebBook, NIST Standard Reference Database 69.
- Menon, E.S. (2005). Gas Pipeline Hydraulics. CRC Press. Ch. 2.
- Osiadacz, A.J. (1987). Simulation and Analysis of Gas Networks. Spon. Ch. 2.
- Popiel, C.O. & Wojtkowiak, J. (1998). Simple formulas for thermophysical properties of
  liquid water for heat transfer calculations (from 0 °C to 150 °C). Heat Transfer
  Engineering 19(3):87–101. doi:10.1080/01457639808939929
- Rossman, L.A. (2000). EPANET 2 Users Manual. EPA/600/R-00/057, U.S. Environmental
  Protection Agency. Ch. 12, analysis algorithms.
- Schiller, L. (1922). Untersuchungen über laminare und turbulente Strömung.
  Forschungsarbeiten auf dem Gebiete des Ingenieurwesens 248. VDI-Verlag.
- Smith, J.M., Van Ness, H.C. & Abbott, M.M. (2005). Introduction to Chemical Engineering
  Thermodynamics, 7th ed. McGraw-Hill. §3.7, generalized correlations for gases.
- Todini, E. & Pilati, S. (1988). A gradient algorithm for the analysis of pipe networks. In
  Coulbeck & Orr (eds.), Computer Applications in Water Supply, Vol. 1, pp. 1–20.
- Todini, E. & Rossman, L.A. (2013). Unified framework for deriving simultaneous equation
  algorithms for water distribution networks. J. Hydraul. Eng. 139(5):511–526.
  doi:10.1061/(ASCE)HY.1943-7900.0000703
- Wegstein, J.H. (1958). Accelerating convergence of iterative processes. Comm. ACM
  1(6):9–13. doi:10.1145/368861.368871
