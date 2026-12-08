# SciML & Bayesian MCMC Diagnostics Gate Reference

Mandatory numerical, statistical, and leakage gates for cryogenic thermal inverse problems (estimating $C(T)$, $G(T)$, parasitic heat loads $Q_2$, contact conductance `TCC`, or neural/reduced-order surrogates).

## 1. Differentiability & Gradient Verification (SciML / ODE / Surrogates)

Before running HMC/NUTS, L-BFGS, or adjoint sensitivity on any differentiable thermal model (JAX, PyTorch, Diffrax, custom adjoint):
1. **Finite-Difference Check:** Compare reverse/forward-mode AD gradients $\nabla_\theta \mathcal{L}$ against central finite differences:
   $$\frac{\mathcal{L}(\theta + \epsilon e_i) - \mathcal{L}(\theta - \epsilon e_i)}{2\epsilon}, \qquad \epsilon \approx 10^{-6} \max(1, |\theta_i|)$$
   - **Hard Gate (`float64`):** Relative error $< 10^{-6}$ across all parameters (or $< 10^{-3}$ in `float32`, though **`float64` is strongly recommended** for stiff cryogenic ODEs and HMC leapfrog integration).
2. **ODE Solver Tolerance Discipline:** Set ODE tolerances (`rtol <= 1e-8`, `atol <= 1e-10`) tight enough that likelihood noise from adaptive step-size switching does not create artificial roughness in $\nabla_\theta \log p(y|\theta)$ (which triggers NUTS divergences!).
3. **Conservation Audit on Surrogates:** A PINN or neural surrogate MUST still pass the exact same enthalpy balance check (`scripts/energy_balance_check.py`) as the full FEM model before being used inside MCMC.

## 2. Hard MCMC / NUTS Convergence Gates

Run at least **4 independent chains** with dispersed over-dispersed initializations. Every parameter $\theta_i$ and every derived physical Quantity of Interest ($C$, $G$, $Q_2$, predicted $T(t)$) must satisfy:

| Diagnostic | Hard Gate | Failure Action |
|---|---|---|
| Post-warmup `divergences` | `== 0` | `FAIL`. Do NOT ignore "just a few" divergences — they bias posterior tails. Reparameterize (non-centered), tighten ODE tolerances, or raise `target_accept` (0.90–0.99). |
| Split-$\hat{R}$ (rank-normalized) | `< 1.01` | `FAIL`. Chains have not mixed; inspect trace plots for multimodality or label switching. |
| `ESS_bulk` | `> 400` (minimum > 100/chain) | `FAIL`. High autocorrelation; run longer or reparameterize correlated pairs (e.g., $C$ vs $G$ via $\tau = C/G$). |
| `ESS_tail` | `> 400` | `FAIL`. Credible interval tails (5%/95%) are unreliable. |
| Energy Bayesian Fraction of Missing Information (E-BFMI) | `> 0.3` | `WARN`/`FAIL`. Poor momentum exploration; funnel geometry likely. |
| Max treedepth saturation | `0%` (or `< 1%` warning) | `WARN`. U-turn not reached; check stiff ridge or unidentifiable parameter combinations. |

## 3. Parameterization & Physical Identifiability

- **Non-Centered Parameterization:** For hierarchical sensor biases, joint conductances across cool-downs, or multi-run parasitic heat loads:
  $$\theta_j = \mu + \sigma z_j, \qquad z_j \sim \mathcal{N}(0, 1)$$
  Eliminates Neal's funnel when $\sigma$ approaches 0.
- **Strict Positivity & Log-Scale Transforms:** Physical parameters ($C > 0$, $G > 0$, `TCC` $> 0$, noise $\sigma > 0$) must be sampled on unconstrained log/softplus scales with weakly informative physically bounded priors — never truncated hard walls that break HMC reflection geometry.
- **Edge-Pinned Posteriors = `FAIL`:** If $> 5\%$ of posterior mass piles up against a prior boundary or optimizer box constraint, the model has structural/model-form error (e.g., unmodeled parasitic leak, wrong sensor mounting lag, wrong `TOFFST` or mass). Reject the fit and diagnose physics instead of widening bounds blindly.
- **Distinguish Physical Boundaries:** Keep object-level heat capacity/conductance ($q_c, C_{\text{obj}}$), total assembly load ($N$), and cold-stage load ($Q_2$) explicitly distinct in the generative model; never conflate them into one lumped nuisance parameter.

## 4. Predictive Checks & Simulation-Based Calibration (SBC)

1. **Prior Predictive Check (Before Looking at Experimental Data):**
   - Draw $\theta^{(s)} \sim p(\theta)$ and simulate $y^{(s)} \sim p(y \mid \theta^{(s)})$.
   - Verify generated temperatures stay positive ($T > 0\,\text{K}$), cool-down/warm-up timescales span plausible physics, and enthalpy balance holds.
2. **Simulation-Based Calibration (SBC — Talts et al., 2018):**
   - With fixed PRNG seeds and the exact generative model, draw $M$ synthetic datasets $(\theta^{\text{true}}_m, y_m)$, run the **exact** production inference pipeline on each $y_m$, and check rank-statistic uniformity (e.g., Kolmogorov-Smirnov / $\chi^2$ / empirical CDF envelope) plus posterior shrinkage and z-score calibration.
   - Non-uniform SBC ranks expose bugs in likelihood, ODE integration, or sampler geometry *before* touching real cryostat data.
3. **Posterior Predictive Check (PPC):**
   - Plot per-sensor posterior predictive trajectories $T_{\text{pred}}(t)$ and standardized residuals $(T_{\text{obs}} - T_{\text{pred}})/\sigma$ against time and temperature.
   - Check residual autocorrelation (lag-1 autocorrelation $\gg 0$ indicates unmodeled thermal dynamics or correlated thermometer drift; iid Gaussian noise assumption is violated and credible intervals are artificially narrow!).

## 5. Zero Truth Leakage Policy

- **Strict Firewall:** Held-out ground truth (synthetic truth parameters, hidden benchmark values, or a held-out second physical validation mass) MUST NEVER be read by or used to tune:
  - the estimator code,
  - prior distributions or bounds,
  - time-window selection or steady-state trimming,
  - noise model hyperparameters or basis truncation.
- **Evaluation Protocol:** Freeze inference config, priors, code git SHA, and seed; generate and hash the posterior artifact; only then run an independent evaluator script comparing frozen predictions against held-out truth.
- **Honest Provenance Report:** Always log versions, exact CLI commands, input/output SHA-256 hashes, real denominators (total runs attempted vs converged), dropped/excluded windows, and explicit causes of non-identifiability.
