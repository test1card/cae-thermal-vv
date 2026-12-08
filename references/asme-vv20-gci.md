# ASME V&V 20 & Celik Grid Convergence Index (GCI) Reference

Authoritative mathematical specification for spatial and temporal discretization verification used by `scripts/gci_check.py`.

## 1. Grid Definition & Refinement Ratio

Let grids be ordered **fine to coarse**: $h_1 < h_2 < h_3 < \dots < h_n$.
For unstructured 3D meshes with domain volume $V$ and $N_i$ elements:
$$h_i = \left(\frac{V}{N_i}\right)^{1/3} \quad \text{(or in 2D: } h_i = \left(\frac{A}{N_i}\right)^{1/2}\text{)}$$

Refinement ratios:
$$r_{21} = \frac{h_2}{h_1}, \qquad r_{32} = \frac{h_3}{h_2}$$

**Hard Gate (ASME V&V 20-2009 / Celik et al., 2008):**
- Require $r_{21} \ge 1.3$ and $r_{32} \ge 1.3$.
- Smaller $r$ amplifies iterative, round-off, and CAD-faceting noise relative to discretization error $\varepsilon$.

## 2. Convergence Classification (Roache Ratio $R$)

Define solution differences:
$$\varepsilon_{21} = f_2 - f_1, \qquad \varepsilon_{32} = f_3 - f_2, \qquad R = \frac{\varepsilon_{21}}{\varepsilon_{32}}$$

Under the single-term asymptotic expansion $f(h) = f_{\text{exact}} + C h^p$:
$$\frac{\varepsilon_{32}}{\varepsilon_{21}} = \frac{h_3^p - h_2^p}{h_2^p - h_1^p} = r_{21}^p \frac{r_{32}^p - 1}{r_{21}^p - 1} \equiv g(p)$$

For any $r_{21} > 1, r_{32} > 1$, $g(p)$ is strictly monotonically increasing on $(0, \infty)$ with:
$$\lim_{p \to 0^+} g(p) = \frac{\ln r_{32}}{\ln r_{21}} \implies R_{\text{crit}} = \frac{\ln r_{21}}{\ln r_{32}}$$

| Condition | Regime | Gate Verdict |
|---|---|---|
| $0 < R < R_{\text{crit}}$ ($0 < R < 1$ when $r_{21} = r_{32}$) | Monotonic convergence ($p > 0$ unique) | Eligible for `PASS` |
| $R < 0$ | Oscillatory convergence/divergence | `FAIL` |
| $R \ge R_{\text{crit}}$ ($R \ge 1$ when $r_{21} = r_{32}$) | Monotonic divergence ($p \le 0$) | `FAIL` |
| $\varepsilon_{21} \approx 0$ and $\varepsilon_{32} \approx 0$ | Mesh-insensitive / zero signal | `INCONCLUSIVE` |

## 3. Observed Order $p$ (Exact Unequal-$r$ & `expm1` Safety)

Celik et al. (2008) write the fixed-point equation:
$$p = \frac{1}{\ln r_{21}} \left[ \ln\!\left|\frac{\varepsilon_{32}}{\varepsilon_{21}}\right| + q(p) \right], \qquad q(p) = \ln\!\left(\frac{r_{21}^p - s}{r_{32}^p - s}\right), \qquad s = \operatorname{sign}\!\left(\frac{\varepsilon_{32}}{\varepsilon_{21}}\right)$$

**Why `scripts/gci_check.py` solves $F(p) = 0$ by bracketed root-finding with `math.expm1`:**
1. **Guaranteed convergence:** Celik's fixed-point iteration can oscillate or diverge when $r_{21} \neq r_{32}$ and $r_{32} \gg r_{21}$ or $p$ is small. For monotonic convergence ($s = +1$, $0 < R < R_{\text{crit}}$),
   $$F(p) = p \ln r_{21} + \ln\!\left(\operatorname{expm1}(p \ln r_{32})\right) - \ln\!\left(\operatorname{expm1}(p \ln r_{21})\right) - \ln\!\left(\frac{\varepsilon_{32}}{\varepsilon_{21}}\right)$$
   is strictly increasing and smooth on $(0, \infty)$, so bracketed bisection/secant always converges to machine precision.
2. **No catastrophic cancellation:** Computing $r^p - 1 = e^{p\ln r} - 1$ directly loses significant digits when $p \ln r \ll 1$. Using `math.expm1(p * math.log(r))` preserves full IEEE-754 double precision.
3. **No overflow for large $p$:** For $x = p \ln r \ge 50$, $\ln(\operatorname{expm1}(x)) = x + \operatorname{log1p}(-e^{-x})$ avoids `OverflowError`.

## 4. Richardson Extrapolation & GCI Formulas

Using $D_{21} = \operatorname{expm1}(p \ln r_{21})$ and $D_{32} = \operatorname{expm1}(p \ln r_{32})$:
$$f_{\text{ext}}^{21} = f_1 - \frac{f_2 - f_1}{D_{21}} = \frac{r_{21}^p f_1 - f_2}{r_{21}^p - 1}$$
$$e_a^{21} = \left|\frac{f_1 - f_2}{f_1}\right|, \qquad e_{\text{ext}}^{21} = \left|\frac{f_{\text{ext}}^{21} - f_1}{f_{\text{ext}}^{21}}\right|$$
$$\mathrm{GCI}_{\text{fine,abs}}^{21} = \frac{F_s \, |\varepsilon_{21}|}{D_{21}}, \qquad \mathrm{GCI}_{\text{fine}}^{21} = \frac{F_s \, e_a^{21}}{D_{21}}, \qquad \mathrm{GCI}_{\text{med}}^{32} = \frac{F_s \, e_a^{32}}{D_{32}}$$

Safety factor $F_s$:
- $F_s = 1.25$ for $\ge 3$ grids with verified observed order.
- $F_s = 3.0$ if only 2 grids are available (never allowed for `VERIFIED` results).

When $f_1 \approx 0$ (e.g., near-zero temperature difference or net heat residual), report $\mathrm{GCI}_{\text{fine,abs}}^{21}$ in physical units rather than dividing by zero.

## 5. Proof of Asymptotic Ratio (AR) Algebraic Degeneracy

Many tutorials claim "asymptotic convergence is verified if $\mathrm{AR} = \mathrm{GCI}_{32} / (r_{21}^p \, \mathrm{GCI}_{21}) \approx 1$."
**This is a mathematical tautology whenever $p$ is solved from the same 3 grids.**

*Proof:* By definition of observed order $p$,
$$\frac{\varepsilon_{32}}{\varepsilon_{21}} = r_{21}^p \frac{r_{32}^p - 1}{r_{21}^p - 1} \implies \frac{|\varepsilon_{32}| (r_{21}^p - 1)}{r_{21}^p |\varepsilon_{21}| (r_{32}^p - 1)} \equiv 1$$
Substituting into the asymptotic ratio:
$$\mathrm{AR} = \frac{\mathrm{GCI}_{32}}{r_{21}^p \, \mathrm{GCI}_{21}} = \frac{F_s \frac{|\varepsilon_{32}|/|f_2|}{r_{32}^p - 1}}{r_{21}^p \, F_s \frac{|\varepsilon_{21}|/|f_1|}{r_{21}^p - 1}} = \underbrace{\frac{|\varepsilon_{32}| (r_{21}^p - 1)}{r_{21}^p |\varepsilon_{21}| (r_{32}^p - 1)}}_{=\,1\text{ identically}} \cdot \left|\frac{f_1}{f_2}\right| = \left|\frac{f_1}{f_2}\right|$$

For equal refinement ($r_{21} = r_{32} = r$), $r^p = |\varepsilon_{32}/\varepsilon_{21}|$ cancels immediately, leaving $\mathrm{AR} \equiv |f_1/f_2|$. Any slowly varying triplet with $|f_1 - f_2|/|f_2| < 0.01$ yields $\mathrm{AR} \in [0.99, 1.01]$ **even if $p_{\text{obs}} = 0.25$ or $p_{\text{obs}} = 9.0$ on a 2nd-order element!**

**Required Non-Degenerate Asymptotic Checks:**
1. Compare $p_{\text{obs}}$ against formal order $p_{\text{formal}}$ (e.g., $p_{\text{formal}} = 2$ for quadratic `SOLID291`/`SOLID90` flux or 2nd-order gradients, $p_{\text{formal}} = 3$ for quadratic temperatures in smooth elliptic domains; verify $|p_{\text{obs}} - p_{\text{formal}}|/p_{\text{formal}} \le 0.25$ and check $\mathrm{AR}_{\text{formal}}$ computed with $p_{\text{formal}}$).
2. Add a **4th grid** ($h_1 < h_2 < h_3 < h_4$) and confirm $p_{123} \approx p_{234}$ across the two independent triplets.

## 6. Singularity & Non-Smoothness Exclusions

Richardson extrapolation assumes $f(h) = f_{\text{exact}} + C_1 h^p + O(h^{p+1})$. It **fails** at:
- Re-entrant corners, sharp fillets, and bolted washer edges where local flux behaves as $r^{\lambda - 1}$ ($\lambda < 1$) producing $h^p \ln h$ or fractional-order terms.
- Point heat sources / single-node constraints (`F`, `D` on a single node).
- Discontinuous contact status switching (open $\leftrightarrow$ closed) between meshes.

**Rule:** Never run point-wise GCI on a singular node. Extract integrated boundary heat flow (`FSUM,,HEAT`), sensor-pad averaged temperature away from geometric singularities, or effective thermal conductance $G = Q/\Delta T$.

## 7. Time-Step Convergence & MMS Checklist

- **Temporal GCI:** Hold the verified spatial mesh fixed and run $\ge 3$ uniform time steps ($\Delta t_1 < \Delta t_2 < \Delta t_3$ with $r_t \ge 1.3$, e.g., $\Delta t, 2\Delta t, 4\Delta t$) using `AUTOTS,OFF` during the study so the solver does not silently override $\Delta t$.
- **Method of Manufactured Solutions (MMS) / Analytical Benchmark:** Before trusting custom APDL macros, user material subroutines, or SciML PDE solvers on complex cryostat CAD, verify code order of accuracy on a 1D/3D analytical transient conduction benchmark (e.g., nonlinear $k(T) = k_0 T^\beta$, $c_p(T) = c_0 T^3$, exact $L_2$ error slope $= p_{\text{formal}}$).
