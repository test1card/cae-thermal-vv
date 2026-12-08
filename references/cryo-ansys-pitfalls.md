# Cryogenic & Vacuum Ansys MAPDL / DPF Pitfalls

Field-tested failure modes in 4–300 K vacuum thermal FEM with Ansys MAPDL and PyDPF.

## 1. Cryogenic Material Properties: OFHC Cu RRR & Debye $T^3$

- **Conductivity peak & RRR sensitivity:** Between 4 K and 50 K, Oxygen-Free High-Conductivity (OFHC) copper thermal conductivity $k(T)$ varies by more than an order of magnitude depending on Residual Resistivity Ratio ($\text{RRR} = \rho_{295\text{K}}/\rho_{4\text{K}}$):
  - At 4.2 K: $\text{RRR}=50 \Rightarrow k \approx 300\,\text{W/(m}\cdot\text{K)}$; $\text{RRR}=100 \Rightarrow k \approx 620\,\text{W/(m}\cdot\text{K)}$; $\text{RRR}=300 \Rightarrow k \approx 1800\,\text{W/(m}\cdot\text{K)}$.
  - Peak near 10–25 K can exceed $1000\text{--}4000\,\text{W/(m}\cdot\text{K)}$ before falling toward $\sim 400\,\text{W/(m}\cdot\text{K)}$ at 300 K.
  - **Rule:** Never assume "copper = 400 W/(m·K)" below 100 K, and never assume catalog RRR equals machined/brazed part RRR without annealing provenance (cold work destroys RRR).
- **Debye $T^3$ Specific Heat Collapse:** Copper $c_p$ drops from $\sim 385\,\text{J/(kg}\cdot\text{K)}$ at 300 K to $\sim 0.09\,\text{J/(kg}\cdot\text{K)}$ at 4 K ($\sim 4000\times$ smaller). Stainless steel (304L/316L) and G10/FR4 also collapse by orders of magnitude.
- **Diffusivity Spike:** $\alpha = k / (\rho c_p)$ increases by $10^3\text{--}10^4\times$ at 4–20 K compared to 300 K. A mesh and time step sized for 300 K will violate Fourier bounds at 4 K.

## 2. `THOPT,FULL` vs `THOPT,QUASI` (Silent Nonlinearity Trap)

In transient thermal analysis, Ansys offers `THOPT,QUASI` (evaluates $k(T)$ and $c_p(T)$ at the start-of-step temperature without full Newton-Raphson iterations within the substep) and `THOPT,FULL` (full Newton-Raphson equilibrium iterations updating $k(T)$, $c_p(T)$, radiation, and temperature-dependent `TCC` at every substep).

- **Trap:** Under `THOPT,QUASI`, a heater pulse at 4 K where $c_p \propto T^3$ changes by $10\times$ across a single step produces **severe enthalpy non-conservation** ($\int P\,dt \neq \Delta H$) with zero solver error!
- **Mandate:**
  ```apdl
  THOPT,FULL,0.05,64        ! Full Newton-Raphson; verify convergence every substep
  NEQIT,50                  ! Adequate equilibrium iterations per substep
  CNVTOL,HEAT,,1e-4,2,1e-9  ! Explicit heat-flow convergence criterion (adjust MINREF to cryo load!)
  CNVTOL,TEMP,,1e-5,2,1e-6  ! Explicit temperature increment tolerance
  ```
- **MINREF Trap:** Ansys default `MINREF` for `HEAT` can be far larger than micro/milliwatt cryogenic loads, causing the solver to declare "converged" on iteration 1! Always set `MINREF` at least $10^{-3}\times$ smaller than the smallest active heat load.

## 3. `MPTEMP` / `MPDATA` Table Range & Flat Clamping

Ansys linearly interpolates between `MPTEMP` points and **silently holds the endpoint value constant (flat clamping)** outside $[T_{\text{tab,min}}, T_{\text{tab,max}}]$.
- **Trap:** A cool-down simulation starting at 300 K with a table stopping at 100 K, or undershooting transiently to 3.5 K with a table starting at 4.0 K, silently runs with wrong $k$ and $c_p$ and prints no fatal error.
- **Mandate:**
  1. Tabulate $k(T)$ and $c_p(T)$ with dense logarithmic spacing below 50 K (e.g., 1.5, 2, 3, 4, 5, 6, 8, 10, 12, 15, 20, 25, 30, 40, 50, 70, 100, 150, 200, 250, 300, 350 K) — ensure `MPTEMP` limits strictly bracket $[T_{\min}, T_{\max}]$ of every node at every substep.
  2. Use `MPDATA,ENTH` (enthalpy density $\int \rho c_p\,dT$) if sharp phase/Debye transitions occur, or verify exact integral energy balance $\Delta H = \int (P_{\text{in}} - Q_{\text{out}})\,dt$ post-solve.

## 4. Element Choice: `SOLID291` (Tet10) & `SOLID90` (Hex20)

- Prefer **`SOLID291`** (current-technology 10-node quadratic thermal tetrahedron) for complex CAD geometries and **`SOLID90`** (20-node quadratic thermal hexahedron) for swept straps/cylinders. `SOLID87` is legacy tet10.
- **Ban linear `TET4`** (`SOLID70` degenerated to tetrahedron): constant-gradient element produces artificial thermal stiffness, poor heat-flux recovery, and bad reaction sums on curved surfaces.
- Place $\ge 2$ quadratic elements through thin thermal straps, radiation shields, and flange walls.

## 5. Vacuum Contact Resistance & `CONTA174 KEYOPT(1)` Trap

In high vacuum ($< 10^{-5}\,\text{mbar}$), gas conduction vanishes; heat across bolted or pressed joints flows exclusively through microscopic metal-to-metal asperities (strongly dependent on clamping force, surface finish, gold/indium foil, and temperature $G_c \propto T^n$).

- **Fatal `CONTA174` Default Trap:**
  - `KEYOPT(1) = 0` (DEFAULT): Structural DOFs only (`UX, UY, UZ`). **Thermally completely inert** — zero heat crosses the joint!
  - `KEYOPT(1) = 2`: Pure thermal contact (`TEMP` DOF only). Use for thermal-only `SOLID291`/`SOLID90` models.
  - `KEYOPT(1) = 1`: Coupled structural-thermal (`UX, UY, UZ, TEMP`). Use with `SOLID226`/`SOLID227`.
- **Verification Deck Pattern:**
  ```apdl
  ET,10,CONTA174
  KEYOPT,10,1,2       ! MANDATORY: TEMP DOF for pure thermal contact
  KEYOPT,10,12,5      ! Bonded (always) for pre-torqued bolted joint thermal model
  R,10,,,,,,          ! Define TCC via real constant R(14) or TB,INTER
  RMORE,,,,,,,tcc_val ! Verify units: W/(m^2*K) in SI vs mW/(mm^2*K) in mm-tonne-s!
  ```
- **Post-Solve Audit:** Query contact heat flux (`CONT,FLUX` / DPF thermal contact results) on every contact pair. If `Q_contact == 0` across a loaded joint, contact is dead (wrong `KEYOPT(1)`, inverted target normal, or pinball radius smaller than gap).

## 6. Global Energy Balance (`FSUM,,HEAT` & DPF `.rth`)

- In MAPDL `/POST1`: select constrained/boundary nodes (`NSEL`) and execute `FSUM,,HEAT` (or `PRRSOL,HEAT` for reaction heat flow at fixed-`TEMP` boundaries).
- **Important:** `FSUM,,HEAT` sums nodal heat flows over the *currently selected* elements and nodes; always select `ESEL,ALL` or the exact domain body before summing boundary reaction sets, and verify:
  $$\sum Q_{\text{heater/flux}} + \sum Q_{\text{reaction}} = 0 \quad (\text{steady state})$$
- In transient `.rth` via DPF: export boundary heat flows and integrate stored enthalpy $H(t) = \int_V \rho(x) h(T(x,t))\,dV$ at each output substep, then pass the CSV to `scripts/energy_balance_check.py transient`.

## 7. `TOFFST` Kelvin Discipline & Radiation

- Radiation (`SF,,RDSF`, `RADOPT`, `AUX12`) and Debye properties require absolute temperature $T$ in Kelvin.
- **Recommended Convention:** Work natively in **Kelvin** everywhere (`TOFFST,0`, all `MPTEMP`, `D`, `IC`, `TUNIF`, and `SBCT` Stefan-Boltzmann constant in SI: $\sigma = 5.670374419\times 10^{-8}\,\text{W/(m}^2\cdot\text{K}^4)$).
- Never mix Celsius boundary conditions with Kelvin `MPTEMP` tables or forget `TOFFST,273.15` when using Celsius.

## 8. The CAD-Unit / Centroid Trap (SI vs `mm-tonne-s`)

CAD exports (STEP/IGES/Parasolid) frequently import in **millimeters** while MAPDL scripts enter material properties in **SI meters** (or vice versa):
- Volume scales by $10^9$ (1 mm$^3$ vs 1 m$^3$).
- Thermal resistance $R = L/(kA)$ scales by $10^3$ (1000× wrong $\Delta T$!).
- Volumetric heat generation $q''' = P/V$ scales by $10^9$.
- **Mandatory Pre-Solve Check:** Compute total mesh volume (`VSUM` / element volume sum), bounding box (`*GET,,NODE,,MNLOC/MXLOC`), and `mass = rho * V` against weighed hardware mass (the "1g / mass sanity check") via `scripts/fourier_units_check.py` before running any solver.
