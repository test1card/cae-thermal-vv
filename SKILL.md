---
name: cae-thermal-vv
description: Engineering Verification & Validation (V&V) rules, hard quantitative gates, and stdlib-only deterministic validators for cryogenic and vacuum thermal FEM (Ansys MAPDL/DPF), ASME V&V 20 / Celik GCI, mesh and energy-balance checks, time-step convergence, and SciML/Bayesian MCMC thermal inverse workflows.
---

# Cryogenic Thermal FEM & SciML V&V (`cae-thermal-vv`)

Zero-bureaucracy Verification & Validation workflow for cryogenic/vacuum thermal FEM (Ansys MAPDL/DPF) and SciML/Bayesian thermal parameter inference. No claim of temperature, heat load, conductance, heat capacity, or margin is valid until deterministic checks pass.

## 1. Two-Level Status Model

Every simulation or inference run carries exactly one status:

| Status | Meaning | Allowed Claims | Required Evidence |
|---|---|---|---|
| `DIAGNOSTIC` | Setup, mesh, connectivity, contact, or convergence check | **None** — NOT an engineering result | Deck lint, unit check, solver log inspection |
| `VERIFIED` | Quantitative engineering result | Quantitative numbers with stated error bar | Units/1g check + mesh integrity + energy balance + residual history + singularity check + stated discretization error (3-grid GCI with $r \ge 1.3$, $0 < R < R_{\text{crit}}$, non-degenerate AR check + 3-step $\Delta t$ check for final/critical results) |

**Deterministic Authority (Fail-Closed):**
- The LLM prepares APDL decks, Python scripts, and hypotheses — never fabricates or overrides verdicts.
- Deterministic validators (`scripts/*.py`) and `ansys-thermal-vv` MCP tools emit authoritative JSON verdicts:
  - `PASS` (exit `0`) — gate met.
  - `WARN` (exit `0`) — non-ideal condition (e.g., 3-grid AR degeneracy unconfirmed, low $\mathrm{Fo}_{\Delta x}$, mid-band energy drift); must be stated explicitly with any `VERIFIED` result.
  - `FAIL` (exit `1`) — hard gate violated; **blocks `VERIFIED` status**.
  - `INCONCLUSIVE` (exit `2`) — zero signal or degenerate inputs; cannot be treated as `PASS`.

## 2. Five Hard Rules

1. **Never quote a `DIAGNOSTIC` run as an engineering result.** Only `VERIFIED` runs with zero `FAIL`/`INCONCLUSIVE` verdicts may support claims of $T$, $q$, $C$, $G$, $Q_2$, cool-down time, or thermal margin.
2. **Verify units, mass, and cryo physics before solving.** Check `SI` vs `mm-tonne-s`, 1g/mass-volume ($|\rho V - m|/m \le 1\%$), `TOFFST` Kelvin discipline, `THOPT,FULL`, full `MPTEMP`/`MPDATA` coverage (zero flat clamping), and active `CONTA174` thermal DOF (`KEYOPT(1)=2` or `1`, never `0`).
3. **Require energy conservation and clean residual history.** Every `VERIFIED` run must pass steady (`FSUM,,HEAT` / DPF `.rth`) and transient ($P_{\text{in}} - Q_{\text{out}} - dH/dt$) energy balance with `CNVTOL,HEAT` `MINREF` well below cryogenic loads.
4. **Quantify discretization error honestly.** Zero negative Jacobians, skewness $< 0.80$ (target $\le 0.50$), quadratic elements (`SOLID291`/`SOLID87`/`SOLID90`, never linear `TET4`), $\ge 2$ elements across thin walls, $\ge 3$-grid Celik GCI ($r \ge 1.3$, $0 < R < R_{\text{crit}}$, `expm1`, non-degenerate AR via `--formal-order` or 4th grid, singularities excluded), and $\ge 3$-step $\Delta t$ convergence with upper/lower Fourier bounds.
5. **Verify before validating; zero truth leakage.** Complete numerical verification before touching data; separate calibration from held-out per-sensor validation; edge-pinned knobs = `FAIL`; SciML/MCMC must pass AD-vs-FD $< 10^{-6}$, `divergences == 0`, $\hat{R} < 1.01$, `ESS_bulk/tail > 400`, SBC/PPC, and zero leakage.

## 3. Fail-Closed Pairing with `ansys-thermal-vv` MCP Tools & Local Validators

| Step | Phase | `ansys-thermal-vv` MCP Tool | Local Stdlib Validator |
|---|---|---|---|
| 1 | Pre-solve deck & unit audit | `validate_thermal_deck` | `scripts/fourier_units_check.py` |
| 2 | Mesh quality audit | `check_mesh_quality` | *(hard mesh gates in §4.2)* |
| 3 | Batch solve execution | `run_mapdl_batch` | *(capture `.err`, `.out`, versions, hashes)* |
| 4 | Post-solve `.rth` & balance audit | `inspect_rth_thermal` | `scripts/energy_balance_check.py` |
| 5 | Spatial & temporal GCI | `compute_gci_study` | `scripts/gci_check.py` |
| 6 | Inverse / MCMC validation | *(frozen held-out evaluator)* | *(§4.7 NUTS, SBC, PPC, zero-leakage gate)* |

All scripts in `scripts/` use **Python 3 stdlib only** (zero third-party dependencies, zero network/shell calls) and explicitly reject `NaN`, `Inf`, and path traversal (`..`).

## 4. Hard Quantitative Gates

### 4.1 Units & 1g/Mass Density Sanity

| Quantity | SI (`m-kg-s-K-W-J`) | `mm-tonne-s` (`mm-tonne-s-K-mW-mJ`) | Conversion (`SI` $\to$ `mm-tonne-s`) |
|---|---|---|---|
| Length $L$ | $\text{m}$ | $\text{mm}$ | $\times 10^{3}$ |
| Mass $m$ | $\text{kg}$ | $\text{tonne}$ | $\times 10^{-3}$ |
| Power $P$, Energy $E$ | $\text{W}$, $\text{J}$ | $\text{mW}$, $\text{mJ}$ | $\times 10^{3}$ |
| Density $\rho$ | $\text{kg/m}^3$ (`50..25000`) | $\text{tonne/mm}^3$ (`5e-11..2.5e-8`) | $\times 10^{-12}$ |
| Specific heat $c_p$ | $\text{J/(kg}\cdot\text{K)}$ (`1e-3..1.5e4`) | $\text{mJ/(tonne}\cdot\text{K)}$ (`1e3..1.5e10`) | $\times 10^{6}$ |
| Conductivity $k$ | $\text{W/(m}\cdot\text{K)}$ | $\text{mW/(mm}\cdot\text{K)}$ | $\times 1$ (**identical**) |
| Conductance $h$, `TCC` | $\text{W/(m}^2\cdot\text{K)}$ | $\text{mW/(mm}^2\cdot\text{K)}$ | $\times 10^{-3}$ |
| Diffusivity $\alpha$ | $\text{m}^2/\text{s}$ | $\text{mm}^2/\text{s}$ | $\times 10^{6}$ |

- **Cryogenic $c_p$ note:** Debye $T^3$ metals at 4 K drop to $c_p \sim 0.01\text{--}0.1\,\text{J/(kg}\cdot\text{K)}$ ($10^4\text{--}10^5\,\text{mJ/(tonne}\cdot\text{K)}$).
- **1g / Mass-Volume Check:** Verify $|\rho V - m|/m \le 1\%$ against weighed part mass before solving to catch millimeter-vs-meter ($10^9$ volume) CAD import errors.

### 4.2 Mesh Quality & Element Choice

| Check | Target | Hard Gate (`FAIL` if violated) | Notes |
|---|---|---|---|
| Negative Jacobian | `0` | Any element $\le 0$ | Fatal; never post-process |
| Skewness | $\le 0.50$ | $\ge 0.80$ in thermally active region | Check heater/contact zones first |
| Element order | `SOLID291` / `SOLID90` | Linear `TET4` (`SOLID70` tet) | `SOLID291` preferred over legacy `SOLID87` |
| Thin heat-carrying walls | $\ge 2$ quadratic across thickness | $< 2$ across straps, shields, flanges | Prevents artificial flux bias |
| High-gradient transitions | Smooth local grading | Size jump or seam on heater/sensor pad | Exclude singular corners from point GCI |

### 4.3 ASME V&V 20 / Celik GCI Gate
See [references/asme-vv20-gci.md](references/asme-vv20-gci.md) for full derivations.
- **Minimum Grids:** $\ge 3$ systematically refined meshes ($h_1 < h_2 < h_3$) with refinement ratios $r_{21} = h_2/h_1 \ge 1.3$ and $r_{32} = h_3/h_2 \ge 1.3$. Any $r < 1.3 \implies$ `FAIL`.
- **Convergence Ratio:** $R = \varepsilon_{21}/\varepsilon_{32}$ where $\varepsilon_{21} = f_2 - f_1$, $\varepsilon_{32} = f_3 - f_2$. Monotonic convergence requires $0 < R < R_{\text{crit}}$ where $R_{\text{crit}} = \ln(r_{21})/\ln(r_{32})$ ($= 1$ for equal $r$). Oscillatory ($R < 0$) or divergent ($R \ge R_{\text{crit}}$) $\implies$ `FAIL`.
- **Asymptotic Ratio Degeneracy Warning:** For 3 grids solved for observed order $p$, the textbook asymptotic ratio $\mathrm{AR} = \mathrm{GCI}_{32} / (r_{21}^p \, \mathrm{GCI}_{21})$ **algebraically degenerates to $|f_1/f_2|$** and does **NOT** prove asymptotic convergence. Confirm asymptotic range by:
  1. Comparing $p_{\text{obs}}$ against formal element order $p_{\text{formal}}$ (`--formal-order`), AND/OR
  2. Running a **4th grid** to verify consistent $p_{123} \approx p_{234}$ across consecutive triplets.
- **Numerical Safety & Singularities:** Compute $r^p - 1$ via `math.expm1(p * math.log(r))`. Exclude re-entrant corners, point loads, and sharp contact edges ($h^p \log h$ singularities) from point-wise Richardson extrapolation; evaluate integrated heat flow or away-from-singularity sensor regions instead.

### 4.4 Time-Step Convergence & Fourier Bounds
- **Minimum Steps:** $\ge 3$ uniform step sizes ($\Delta t_1 < \Delta t_2 < \Delta t_3$, `AUTOTS,OFF` during study) for final/critical transient results; apply GCI to peak $\Delta T$, time constant $\tau$, and integrated heat $\int Q\,dt$.
- **Implicit Stability $\neq$ Accuracy:** Backward Euler / Newmark implicit integration is unconditionally stable yet inaccurate if $\Delta t$ is large compared to thermal diffusion time $\tau_{\text{diff}} = L^2/\alpha$ ($\mathrm{Fo}_L = \alpha\Delta t/L^2 > 0.1 \implies$ `WARN`; $> 1.0 \implies$ `FAIL`).
- **Lower Coarse-Mesh Oscillation Limit:** Too-small $\Delta t$ on a coarse mesh triggers non-physical spatial undershoot/overshoot ($\mathrm{Fo}_{\Delta x} = \alpha\Delta t/\Delta x^2 < 0.10$ for quadratic elements or $< 0.25$ for linear $\implies$ `WARN`). Fix by refining $\Delta x$ near thermal fronts, not blindly coarsening $\Delta t$.
- **Cryogenic Diffusivity Spike:** At 4–20 K, $c_p \propto T^3$ drops $\sim 10^3\text{--}10^4\times$ while high-RRR Cu $k(T)$ peaks, inflating $\alpha = k/(\rho c_p)$ by $10^3\text{--}10^4\times$. Always evaluate $\mathrm{Fo}$ at $T_{\min}$ and at the conductivity peak, never solely at 300 K.

### 4.5 Cryogenic Ansys MAPDL/DPF Traps
See [references/cryo-ansys-pitfalls.md](references/cryo-ansys-pitfalls.md) for deck patterns and diagnostics.
- **`THOPT,FULL` Mandatory:** Never use `THOPT,QUASI` when $k(T)$ or $c_p(T)$ varies strongly with $T$ (Debye $T^3$ heat capacity, OFHC Cu RRR peak). Enforce `THOPT,FULL` and set `CNVTOL,HEAT` with `MINREF` at least $10^{-3}\times$ smaller than the smallest active cryogenic load.
- **`MPTEMP`/`MPDATA` Full Range Coverage:** Ansys silently flat-clamps properties outside tabulated temperatures. Verify $T_{\text{tab,min}} \le T_{\text{sim,min}}$ and $T_{\text{sim,max}} \le T_{\text{tab,max}}$ for every material and substep (`FAIL` if extrapolated).
- **`CONTA174` Thermally Inert Trap:** Default `KEYOPT(1)=0` carries structural DOFs only (`UX,UY,UZ`) — **zero heat crosses the interface**. Explicitly set `KEYOPT(1)=2` (pure thermal `TEMP`) or `KEYOPT(1)=1` (coupled `UX,UY,UZ,TEMP`), define `TCC` in consistent units, and verify non-zero contact heat flux post-solve.
- **Global & Transient Energy Balance:** Verify steady `FSUM,,HEAT` / DPF `.rth` boundary flux sum (`scripts/energy_balance_check.py steady`) and transient $P_{\text{in}} - Q_{\text{out}} - dH/dt$ (`scripts/energy_balance_check.py transient`, e.g., $\le 1\,\mu\text{W}$ equivalent residual power on cryogenic benchmarks).
- **`TOFFST` Kelvin Discipline:** Work natively in Kelvin (`TOFFST,0`) with all `MPTEMP`, `IC`, `D`, and radiation temperatures in K (or consistently in $^\circ\text{C}$ with `TOFFST,273.15`). Never mix K tables with $^\circ\text{C}$ BCs.
- **Per-Sensor Transient Validation:** Validate against **individual thermometer traces** at exact physical mounting coordinates (accounting for sensor thermal lag), never solely against body-averaged temperatures.

Canonical APDL guardrails (verified via `validate_thermal_deck`):
```apdl
TOFFST,0                   ! Native Kelvin discipline (all MPTEMP/IC/D/SBCT in K)
ET,1,SOLID291              ! Quadratic 10-node thermal tet (never linear TET4)
ET,10,CONTA174             ! Surface-to-surface contact
KEYOPT,10,1,2              ! MANDATORY: pure thermal TEMP DOF (0 = thermally inert!)
THOPT,FULL,0.05,64         ! Full Newton-Raphson for T^3 Debye cp(T) & RRR k(T)
CNVTOL,HEAT,,1e-4,2,1e-9   ! MINREF << smallest cryogenic heat load (W)
```

### 4.6 Verification Before Validation & Calibration Discipline
- **Order of Operations:** Complete code + solution verification (mesh, time step, iterative tolerance, energy conservation) **before** touching experimental data.
- **ASME V&V 20 Validation Budget:** Combine numerical, input, and experimental uncertainties as $u_{\text{val}} = \sqrt{u_{\text{num}}^2 + u_{\text{input}}^2 + u_{\text{D}}^2}$ (with $u_{\text{num}} = \mathrm{GCI}/k$) and compare against comparison error $E = S - D$.
- **Calibration $\neq$ Validation:** Fitting contact conductance `TCC` or RRR to dataset A is *calibration*; validation requires predicting a held-out regime (different power, base temperature, or second thermal mass) with **frozen** calibrated parameters.
- **Edge-Pinned Knobs = `FAIL`:** Any calibrated parameter converging onto its prior/optimizer bound indicates model-form error (missing parasitic load, wrong geometry, wrong BC), not a valid fit.

### 4.7 SciML & Bayesian MCMC Diagnostics Gate
See [references/sciml-mcmc-gates.md](references/sciml-mcmc-gates.md) for full checklist.

| Diagnostic | Hard Gate | Action on Violation |
|---|---|---|
| AD vs central FD gradient (`float64`) | Rel. error $< 10^{-6}$ | `FAIL` — fix adjoint/discontinuity before HMC |
| Post-warmup `divergences` | `== 0` | `FAIL` — non-centered reparameterization, tighter ODE `rtol` |
| Split-$\hat{R}$ ($\ge 4$ chains) | `< 1.01` | `FAIL` — check multimodality / poor mixing |
| `ESS_bulk` & `ESS_tail` | `> 400` each | `FAIL` — reparameterize correlated pairs ($C, G$) or draw more |
| Prior / Posterior Predictive & SBC | Plausible physics, calibrated ranks | `FAIL` — fix likelihood or noise autocorrelation model |
| Truth / held-out data leakage | Strictly zero | `FAIL` — freeze estimator/priors before evaluator sees truth |

## 5. Failure Remediation Matrix

| Failure Signal | Likely Root Cause | Action |
|---|---|---|
| `rho * V != mass` by $10^3\text{--}10^9$ | CAD imported in mm with SI deck (or vice versa) | Re-scale geometry or convert properties; re-run `fourier_units_check.py` |
| `Q_contact == 0` across bolted joint | `CONTA174 KEYOPT(1)=0`, inverted normal, or small pinball | Set `KEYOPT(1)=2` (or `1`), check `TCC` units & normal orientation |
| Transient $\Delta H \neq \int(P_{\text{in}}-Q_{\text{out}})\,dt$ | `THOPT,QUASI`, loose `MINREF`, or coarse $\Delta t$ | Switch to `THOPT,FULL`, tighten `CNVTOL,HEAT` `MINREF`, refine $\Delta t$ |
| GCI $R < 0$ or $R \ge R_{\text{crit}}$ | Non-asymptotic mesh, contact switching, or singular corner | Exclude singular zone, lock contact status, refine all 3 grids ($r \ge 1.3$) |
| GCI `WARN` on 3-grid AR degeneracy | Equal-$r$ AR $\equiv |f_1/f_2|$ tautology | Pass `--formal-order` and/or add a 4th grid to confirm $p_{123} \approx p_{234}$ |
| Temperature undershoot at step start | $\mathrm{Fo}_{\Delta x}$ below lower oscillation bound | Refine $\Delta x$ near heater/front (do not hide by coarsening $\Delta t$) |
| MCMC `divergences > 0` or edge-pinned knob | Funnel geometry, rough ODE gradient, or missing physics | Non-centered parameterization, tighten ODE `rtol`, inspect parasitic load |

## 6. Quick CLI Reference (Run from Skill Root)

```bash
# 1. ASME V&V 20 / Celik GCI check
python3 scripts/gci_check.py \
  --h 1.0 1.5 2.25 --f 10.01 10.04 10.16 --formal-order 2.0 --max-gci-pct 1.0

# 2. Steady energy balance (with 1 uW cryogenic ceiling)
python3 scripts/energy_balance_check.py \
  steady --q-in 0.005 --q-out 0.0049994 --abs-tol 1e-6

# 3. Transient energy balance CSV (columns: t,p_in,q_out,h or dh_dt)
python3 scripts/energy_balance_check.py \
  transient --csv run_balance.csv --abs-power-tol 1e-6

# 4. Fourier, Biot, and unit-system sanity check
python3 scripts/fourier_units_check.py \
  --unit-system mm-tonne-s --k 600 --rho 8.96e-9 --cp 9e4 --dt 0.05 --dx 5.0 --length 50.0 --h-conv 0.05
```

## 7. Minimal `VERIFIED` Reporting Block

```text
Status: VERIFIED (or DIAGNOSTIC — not an engineering result)
QoI: <metric> = <value> ± <GCI_fine / posterior CI> (<units>)
Checks:
  Units & 1g/mass:      <PASS|WARN|FAIL> (alpha=<...>, Fo_dx=<...>, Fo_L=<...>)
  Mesh & singularities: <PASS|FAIL> (SOLID291/SOLID90, neg_jac=0, max_skew=<...>, wall_elems>=2)
  Cryo physics/contact: <PASS|FAIL> (THOPT,FULL, MPTEMP brackets [T_min, T_max], CONTA174 KEYOPT(1)=2)
  Discretization GCI:   <PASS|WARN|FAIL> (n_grids>=3, r>=1.3, 0<R<R_crit, p_obs=<...>, asymptotic=<confirmed|unconfirmed>; dt steps>=3)
  Energy & residuals:   <PASS|WARN|FAIL> (steady rel=<...>, transient |E_res|/T=<...> W, solver residual clean)
  Validation & MCMC:    <PASS|FAIL|N/A> (held-out per-sensor E vs u_val; div=0, R_hat<1.01, ESS>400, zero leakage)
  Provenance:           <solver_version, git_sha, input_sha256>
```

## 8. Deep References
- [references/asme-vv20-gci.md](references/asme-vv20-gci.md) — Exact Roache/Celik equations, AR degeneracy proof, `expm1` formulation, time-step & MMS checklist.
- [references/cryo-ansys-pitfalls.md](references/cryo-ansys-pitfalls.md) — OFHC Cu RRR & Debye $T^3$, `THOPT,FULL`, `SOLID291`, vacuum contact resistance, `CONTA174`, `FSUM,,HEAT`, CAD-unit trap.
- [references/sciml-mcmc-gates.md](references/sciml-mcmc-gates.md) — AD vs FD checks, NUTS diagnostics, SBC, non-centered parameterization, leakage bans.
