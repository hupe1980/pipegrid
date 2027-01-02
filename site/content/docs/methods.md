+++
title = "Solver methods and equations"
description = "How pipegrid computes pressure, flow, temperature, transport delays, gas properties, valves and water tanks, with sources for the equations."
weight = 30
+++

A solve has four steps:

1. **Validation.** Every problem of the network is collected and reported at once.
2. **Islands.** The parts connected through pipes, open valves and pumps are found. A part
   with a fixed pressure (a feed or a plant) is solved; a part without one is unsupplied,
   which is an error only if something in it draws or delivers water.
3. **Coupling.** Fluid properties and consumer flows from the current temperatures, then
   pressures and flows, then temperatures; [at once](#temperatures) where that does not
   settle. The stopping test uses the largest temperature
   change and the mismatch in return-controlled flow expressed in kelvin. For shrinking
   changes with ratio r, the estimated remaining change is the latest change times
   r/(1 − r) (Kreyszig 1978, §5.1). The observed ratio cannot prove contraction.
   Both the change and estimate must meet the tolerance (0.1 mK by default). When
   return control can redistribute flow between paths, the preceding change must
   also meet it.
4. **Checks.** Temperatures in the fluid's range, absolute pressures above zero and above
   the vapour pressure of the water (IAPWS-IF97), every consumer's supply above its return temperature.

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
- **Reused factorisation.** Where a step with the last matrix leaves at most 5 % of the residual, it is
  taken instead of a new factorisation (the chord method, Kelley 1995). The end criterion is the same.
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
than was accounted for by demand, losses and storage.

`residual = plant heat + net boundary heat − consumer heat − pipe losses − stored heat`

Net boundary heat (`boundary_heat` in Rust, `boundary_heat_kw` in Python)
counts the enthalpy carried in by feeds and sources and subtracts withdrawals.
A feed taking water out uses the local mixed temperature. A closed circuit has
zero boundary heat. Stored heat is 0 without a time step. The balance excludes pump work. Use it as a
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
  the plain update oscillates. Where a cold start still falls into cooled-out water, the
  solve comes down from a larger demand in steps (numerical continuation; Allgower & Georg
  1990); the result is always a solve of the network as given.
- **Loops over hills.** Warm and cold water of different density drive a flow around a loop, and
  that flow carries the temperatures it comes from. Where the temperatures the pressures are solved
  with swing around the resulting ones, they go only part of the way; both agree within the
  tolerance at the end.
- **Flows and temperatures at once.** Where 20 rounds of a steady state have not settled, Newton's
  method takes over for the temperatures `x` with `G(x) = x`, `G` being one round of flows and
  temperatures. Its linear systems are solved by GMRES (Saad & Schultz 1986; Knoll & Keyes 2004): the
  factorised matrices of the round give each product with the derivative of `G`. Where Newton's steps
  come no closer, the solve follows the solutions of `x = λ·G(x) + (1 − λ)·a` from the known one at
  `λ = 0` to the network's own at `λ = 1`, also where the path turns back (Chow et al. 1978; Allgower &
  Georg 1990, ch. 2 and 6). The result meets the same tolerances as any other. A network can have more
  than one steady state; the solve returns one of them.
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
that service persists at higher temperatures; where the ceiling makes the water boil, the search
starts from below. The previous answer can accelerate a search
within a block. Target changes and fixed-return controls can require more trials.

## Same bits everywhere

Results are equal bit for bit on every platform: x86-64 and ARM, Linux, macOS and Windows,
and WebAssembly, checked by digests of whole solves in CI. Exponentials, logarithms and
powers come from `libm` (musl's library, from Sun's fdlibm), not the platform's, whose
last bits differ between systems (Gladman et al. 2024). For the friction of many pipes at once
logarithms and powers are series of the four operations without branches (Muller 2016), which
compilers turn into vector instructions; square roots and the four operations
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
to it. The balance leaves out the gas's acceleration, which matters near the largest speed at which
gas can leave a pipe, √(p/ρ) (Shapiro 1953, ch. 6). A result above that speed is an error.

The compressibility and density of a mixture follow GERG-2008 (Kunz & Wagner 2012; Kunz et al.
2007, eq. 7.1–7.10): `Z = 1 + δ·∂αʳ/∂δ` with the reduced residual Helmholtz energy αʳ of the
pure components and their departure functions. The density at a pressure is the lowest root,
found by Newton's method from the virial estimate. Where the pressure stops rising with
density before the root, the gas would condense, which is an error. The mixture's viscosity is
Wilke's rule (1950) for the dilute gases plus the density term of Jossi, Stiel & Thodos (1962).
With several gases, each junction holds the mass-weighted mixture of what flows in (Kazi et al.
2022): one sparse linear system per iteration, with a right-hand side per gas. The mixtures
alternate with the pressures, accelerated by an Aitken factor (Irons & Tuck 1969), until no gas's flow changes by more than
10⁻⁹ of the largest flow. A pipe between a heavier gas below and a lighter one above may have no
consistent direction; below 10⁻⁶ of the largest flow it holds some of both. Calorific values
follow ISO 6976:2016. See [Gas networks](@/docs/gas.md).

## Transport delays

With a [time step](@/docs/transport-delays.md), each pipe holds the water it contains as parcels
in order (plug flow; Benonysson 1991; van der Heijde et al. 2017). A step pushes in as much as
the flow delivers and takes the same mass out at the other end, whichever way it flows. A
parcel cools exponentially towards the surroundings by the time it spends in the pipe, and its
temperature profile stays an exponential of position, so a pipe has no numerical diffusion.
The mean temperature leaving in a step is affine in the temperature entering, as in the steady
state, and the same sparse system solves all junctions. A pipe wall at the water's temperature
counts as extra water. A pipe holds at most 512 parcels; beyond that the most similar
neighbours merge, conserving heat.

## Calibration

[`calibrate`](@/docs/calibration.md) minimises the squared residuals, each divided by its
sensor's sigma, over the logarithms of the factors by the Levenberg–Marquardt method (Marquardt
1963) with central differences. Standard errors come from `(JᵀJ)⁻¹` (Bard 1974, ch. 7) and are
widened where the misses exceed the sensors' noise or last from one reading to the next: by the
misfit times √((1 + ρ)/(1 − ρ)), with ρ the correlation of successive residuals (Bayley &
Hammersley 1946). A group whose effect the others reproduce, or whose standard error reaches
its own size, is an error.

## Water networks

[INP files](@/docs/water.md) are solved with the same gradient algorithm and line search, with heads in place of
pressures and one constant density.

- **Friction** by the file's choice: Hazen–Williams, `h = 10.67·L·Q^1.852/(C^1.852·d^4.871)` in SI
  units; Darcy–Weisbach as [above](#friction); or Manning's formula for a full pipe. The
  constants follow the EPANET manual (Rossman et al. 2020), except that Manning's is exact
  where the manual rounds.
- **Pumps** follow a power curve through one or three points, a line through more, or constant
  power; the speed scales them by the affinity laws.
- **One-way links.** A check valve, a pump and the pipe at a full or empty tank let water
  through in one direction. A first solve with a steep penalty on backward flow finds which
  of them close (after Piller et al. 2020); a second one without the closed links gives the result, and is checked:
  no link carries water backwards and none is closed against a pressure that would open it.
- **Bounds.** A flow-control valve is an upper bound on the flow of its link. An emitter is a link
  from its junction to a node without pressure, with `q = c·p^γ`; pressure-driven demand is such a
  link with the law of Wagner et al. (1988), `q = d·((p − p_min)/(p_req − p_min))^e`, between the
  bounds 0 and `d`. The flows still minimise a convex content (Piller et al. 2020), so one answer
  exists, and no state of a valve is guessed.
- **Leakage.** A leak area that grows with the head, `A + m·h`, lets out
  `q = 0.6·√(2g)·(A·√h + m·h^1.5)` (Cassa et al. 2010; van Zyl et al. 2017). Each end of a pipe gives
  half of it at its own head, a junction beside a tank or reservoir all of it, as two emitters that
  let nothing in.
- **Energy.** A pump takes `ρ·g·Q·h/η`. Its efficiency curve is read at the flow of full speed and
  corrected for the speed `s` by `η = 1 − (1 − η₀)·s^−0.1` (Sârbu & Borza 1998).
- **Valves that hold a pressure.** A PRV set to the pressure `s` adds the loss
  `ℓ = max(0, p_in − R(q) − s)` to its own loss `R` and passes water one way. This one equation
  covers the open (`ℓ = 0`), the throttling and the closed valve. For given `ℓ` the network is the
  convex problem above; Newton's method finds `ℓ`, with the slopes from the factorised matrix of the
  last solve. A PRV cannot be part of the minimised content itself (Deuerlein et al. 2009); its loss
  as an unknown beside the content is also the approach of Deuerlein et al. (2023). The equation holds
  within 0.1 Pa in every result. A pressure-sustaining valve is the mirror image,
  `ℓ = max(0, s − p_out − R(q))`.
- **Rules** are decided between two solves, at every rule step (a tenth of the hydraulic step unless
  the file says otherwise), from the flows of the last solve and the tank levels of the moment. A
  change ends the step. Of two rules that set the same link the one with the higher priority wins,
  among equals the first.
- **Linear systems.** Each step solves a symmetric positive definite matrix by a sparse `LDLᵀ`
  factorisation (Davis 2005) in a minimum-degree order, as heat and gas networks do.
- **Pumps of constant power** have no largest lift. One whose water has nowhere to go stands still,
  and what only it supplies has no pressure.
- **Pressures below vacuum** are an error, or on request a result to look at: the equations are solved
  as if water could be pulled.
- **Time.** Flows hold over a step and tank levels follow from them (explicit Euler, as in
  EPANET). A step ends at the next pattern or report time, at a control, and when a tank
  is full or empty.

## Sources

- Allgower, E.L. & Georg, K. (1990). Numerical Continuation Methods. Springer. Ch. 1, 2
  and 6.
- Amestoy, P.R., Davis, T.A. & Duff, I.S. (1996). An approximate minimum degree ordering
  algorithm. SIAM J. Matrix Anal. Appl. 17(4):886–905.
- Bard, Y. (1974). Nonlinear Parameter Estimation. Academic Press. Ch. 7.
- Bayley, G.V. & Hammersley, J.M. (1946). The "effective" number of independent observations
  in an autocorrelated time series. Supplement to J. R. Stat. Soc. 8(2):184–197.
- Benonysson, A. (1991). Dynamic Modelling and Operational Optimization of District Heating
  Systems. PhD thesis, Technical University of Denmark.
- Cassa, A.M., van Zyl, J.E. & Laubscher, R.F. (2010). A numerical investigation into the effect of
  pressure on holes and cracks in water supply pipes. Urban Water J. 7(2):109–120.
  [doi:10.1080/15730620903447613](https://doi.org/10.1080/15730620903447613)
- Chow, S.N., Mallet-Paret, J. & Yorke, J.A. (1978). Finding zeroes of maps: homotopy methods that
  are constructive with probability one. Math. Comp. 32:887–899.
  doi:10.1090/S0025-5718-1978-0492046-9
- Clamond, D. (2009). Efficient resolution of the Colebrook equation. Ind. Eng. Chem. Res.
  48(7):3665–3671. doi:10.1021/ie801626g
- Colebrook, C.F. (1939). Turbulent flow in pipes, with particular reference to the
  transition region between the smooth and rough pipe laws. J. Inst. Civ. Eng. 11(4):133–156.
  doi:10.1680/ijoti.1939.13150
- Collins, M., Cooper, L., Helgason, R., Kennington, J. & LeBlanc, L. (1978). Solving the
  pipe network analysis problem using optimization techniques. Management Science
  24(7):747–760. doi:10.1287/mnsc.24.7.747
- Davis, T.A. (2005). Algorithm 849: a concise sparse Cholesky factorization package. ACM TOMS
  31(4):587–591. doi:10.1145/1114268.1114277
- Davis, T.A. & Palamadai Natarajan, E. (2010). Algorithm 907: KLU, a direct sparse solver
  for circuit simulation problems. ACM TOMS 37(3).
- Deuerlein, J., Simpson, A.R. & Dempe, S. (2009). Modeling the behavior of flow regulating
  devices in water distribution systems using constrained nonlinear programming. J. Hydraul. Eng.
  135(11):970–982. doi:10.1061/(ASCE)HY.1943-7900.0000108
- Deuerlein, J., Elhay, S., Piller, O. & Simpson, A.R. (2023). Modeling flow and pressure control
  in water distribution systems using the Nash equilibrium. J. Water Resour. Plann. Manage. 149(6):04023019.
  doi:10.1061/JWRMD5.WRENG-5889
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
- IEEE 754-2019. Standard for Floating-Point Arithmetic. §5.4.1.
- ISO 2533:1975. Standard Atmosphere. International Organization for Standardization.
- Jossi, J.A., Stiel, L.I. & Thodos, G. (1962). The viscosity of pure substances in the dense
  gaseous and liquid phases. AIChE Journal 8(1):59–63. doi:10.1002/aic.690080116
- Kelley, C.T. (1995). Iterative Methods for Linear and Nonlinear Equations. SIAM. Ch. 5.
- Knoll, D.A. & Keyes, D.E. (2004). Jacobian-free Newton–Krylov methods: a survey of approaches and
  applications. J. Comput. Phys. 193(2):357–397. doi:10.1016/j.jcp.2003.08.010
- Kreyszig, E. (1978). Introductory Functional Analysis with Applications. Wiley. §5.1,
  Banach fixed point theorem.
- Irons, B.M. & Tuck, R.C. (1969). A version of the Aitken accelerator for computer iteration.
  Int. J. Numer. Methods Eng. 1(3):275–277.
- ISO 6976:2016. Natural gas: Calculation of calorific values, density, relative density and Wobbe
  indices from composition.
- Kazi, S.R. et al. (2022). Modeling and optimization of steady flow of natural gas and hydrogen
  mixtures in pipeline networks. arXiv:2212.00961.
- Kunz, O. & Wagner, W. (2012). The GERG-2008 wide-range equation of state for natural gases and
  other mixtures. J. Chem. Eng. Data 57(11):3032–3091. doi:10.1021/je300655b
- Kunz, O., Klimeck, R., Wagner, W. & Jaeschke, M. (2007). The GERG-2004 Wide-Range Equation of
  State for Natural Gases and Other Mixtures. GERG TM15, VDI Verlag.
- Lemmon, E.W. & Span, R. (2006). Short fundamental equations of state for 20 industrial
  fluids. J. Chem. Eng. Data 51(3):785–850. doi:10.1021/je050186n
- Lemmon, E.W., McLinden, M.O. & Friend, D.G. Thermophysical Properties of Fluid Systems.
  NIST Chemistry WebBook, NIST Standard Reference Database 69.
- Marquardt, D.W. (1963). An algorithm for least-squares estimation of nonlinear parameters.
  J. SIAM 11(2):431–441. doi:10.1137/0111030
- Menon, E.S. (2005). Gas Pipeline Hydraulics. CRC Press. Ch. 2.
- Muller, J.-M. (2016). Elementary Functions, 3rd ed. Birkhäuser. Ch. 3 and 11.
- Osiadacz, A.J. (1987). Simulation and Analysis of Gas Networks. Spon. Ch. 2.
- Piller, O., Elhay, S., Deuerlein, J. & Simpson, A.R. (2020). A Content-Based Active-Set
  Method for Pressure-Dependent Models of Water Distribution Systems with Flow Controls. J.
  Water Resour. Plann. Manage. 146(4):04020009. doi:10.1061/(ASCE)WR.1943-5452.0001160
- Popiel, C.O. & Wojtkowiak, J. (1998). Simple formulas for thermophysical properties of
  liquid water for heat transfer calculations (from 0 °C to 150 °C). Heat Transfer
  Engineering 19(3):87–101. doi:10.1080/01457639808939929
- Rossman, L.A. (2000). EPANET 2 Users Manual. EPA/600/R-00/057, U.S. Environmental
  Protection Agency. Ch. 12, analysis algorithms.
- Rossman, L.A., Woo, H., Tryby, M., Shang, F., Janke, R. & Haxton, T. (2020). EPANET 2.2 User
  Manual. EPA/600/R-20/133. Ch. 3 and 12.
- Saad, Y. & Schultz, M.H. (1986). GMRES: a generalized minimal residual algorithm for solving
  nonsymmetric linear systems. SIAM J. Sci. Stat. Comput. 7(3):856–869. doi:10.1137/0907058
- Sârbu, I. & Borza, I. (1998). Energetic optimization of water pumping in distribution systems.
  Periodica Polytechnica Mech. Eng. 42(2):141–152.
- Schiller, L. (1922). Untersuchungen über laminare und turbulente Strömung.
  Forschungsarbeiten auf dem Gebiete des Ingenieurwesens 248. VDI-Verlag.
- Shapiro, A.H. (1953). The Dynamics and Thermodynamics of Compressible Fluid Flow, vol. 1.
  Ronald Press. Ch. 6.
- Todini, E. & Pilati, S. (1988). A gradient algorithm for the analysis of pipe networks. In
  Coulbeck & Orr (eds.), Computer Applications in Water Supply, Vol. 1, pp. 1–20.
- Todini, E. & Rossman, L.A. (2013). Unified framework for deriving simultaneous equation
  algorithms for water distribution networks. J. Hydraul. Eng. 139(5):511–526.
  doi:10.1061/(ASCE)HY.1943-7900.0000703
- van der Heijde, B., Fuchs, M., Ribas Tugores, C., et al. (2017). Dynamic equation-based
  thermo-hydraulic pipe model for district heating and cooling systems. Energy Conversion and
  Management 151:158–169. doi:10.1016/j.enconman.2017.08.072
- van Zyl, J.E., Lambert, A.O. & Collins, R. (2017). Realistic modeling of leakage and intrusion flows
  through leak openings in pipes. J. Hydraul. Eng. 143(9).
  [doi:10.1061/(ASCE)HY.1943-7900.0001346](https://doi.org/10.1061/(ASCE)HY.1943-7900.0001346)
- Wegstein, J.H. (1958). Accelerating convergence of iterative processes. Comm. ACM
  1(6):9–13. doi:10.1145/368861.368871
- Wilke, C.R. (1950). A viscosity equation for gas mixtures. J. Chem. Phys. 18(4):517–519.
  doi:10.1063/1.1747673
