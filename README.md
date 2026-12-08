# `cae-thermal-vv`

Cryogenic and vacuum thermal FEM (Ansys MAPDL/DPF) and SciML/Bayesian MCMC Verification & Validation (V&V) agent skill with zero-dependency Python stdlib ASME V&V 20 validators.

## Two-Level Status Contract

No multi-tier paperwork. Every simulation or inference run is one of two statuses:

- **`DIAGNOSTIC`** — setup, mesh, connectivity, contact, or convergence check. **NOT** an engineering result.
- **`VERIFIED`** — engineering result passing units/1g mass sanity, global & transient energy balance, solver residual history, singularity check, and stated discretization error (3-grid GCI with $r \ge 1.3$, $0 < R < R_{\text{crit}}$, non-degenerate asymptotic check + 3-step $\Delta t$ convergence check for final/critical results).

Validators emit deterministic JSON with `status` in `{"PASS", "WARN", "FAIL", "INCONCLUSIVE"}` and exit codes `0` (`PASS`/`WARN`), `1` (`FAIL`), `2` (`INCONCLUSIVE`).

## What's Inside

```text
cae-thermal-vv/
├── SKILL.md                          # Agent skill instructions (2-level contract, 5 hard rules, gates)
├── references/
│   ├── asme-vv20-gci.md              # Roache/Celik GCI math, AR degeneracy proof, expm1, MMS
│   ├── cryo-ansys-pitfalls.md        # OFHC Cu RRR & Debye T^3, THOPT,FULL, SOLID291, CONTA174, FSUM
│   └── sciml-mcmc-gates.md           # AD vs FD, NUTS diagnostics, SBC, non-centered parameterization
├── scripts/
│   ├── gci_check.py                  # 3+ grid Celik/Roache GCI validator (stdlib-only)
│   ├── energy_balance_check.py       # Steady & transient CSV energy-balance validator (stdlib-only)
│   └── fourier_units_check.py        # Diffusivity, Fourier, Biot & SI/mm-tonne-s sanity (stdlib-only)
└── tests/
    └── test_validators.py            # Comprehensive stdlib unittest suite (28 tests)
```

## Quickstart CLI Examples

All scripts require only Python 3.10+ (zero external packages, zero network/shell calls, explicit `NaN`/`Inf` and path-traversal rejection).

### 1. ASME V&V 20 / Celik GCI (`scripts/gci_check.py`)

```bash
python3 scripts/gci_check.py \
  --h 1.0 1.5 2.25 \
  --f 4.2100 4.2225 4.250625 \
  --formal-order 2.0 \
  --max-gci-pct 1.0
```

- Enforces $r \ge 1.3$ and monotonic convergence $0 < R < R_{\text{crit}} = \ln(r_{21})/\ln(r_{32})$.
- Solves unequal-$r$ Celik order $p$ via monotonic bracketed root-finding using `math.expm1` (cancellation-free).
- Explicitly warns that 3-grid $\mathrm{AR} = \mathrm{GCI}_{32}/(r_{21}^p\,\mathrm{GCI}_{21})$ algebraically degenerates to $|f_1/f_2|$ unless corroborated with `--formal-order` and/or a 4th grid.

### 2. Steady & Transient Energy Balance (`scripts/energy_balance_check.py`)

```bash
# Steady state with 1 uW cryogenic absolute residual ceiling
python3 scripts/energy_balance_check.py \
  steady --q-in 0.005 --q-out 0.0049996 --abs-tol 1e-6

# Transient balance CSV (columns: t, p_in, q_out, and either h or dh_dt)
python3 scripts/energy_balance_check.py \
  transient --csv run_balance.csv --abs-power-tol 1e-6
```

### 3. Fourier, Biot & Unit-System Sanity (`scripts/fourier_units_check.py`)

```bash
# 4 K OFHC Copper in mm-tonne-s (catches SI vs mm-tonne-s 10^6 / 10^12 mistakes)
python3 scripts/fourier_units_check.py \
  --unit-system mm-tonne-s \
  --k 600 --rho 8.96e-9 --cp 9e4 \
  --dt 5e-4 --dx 5.0 --length 100.0 --h-conv 0.5 \
  --mass 8.96e-4 --volume 1e5
```

## Running Tests

```bash
python3 -m unittest discover -s tests -v
```

## Installing as an Agent Skill

Clone the repository and symlink it into your agent skills directory:

```bash
git clone https://github.com/test1card/cae-thermal-vv.git
ln -sfn "$(pwd)/cae-thermal-vv" ~/.agents/skills/cae-thermal-vv
```

Pairs cleanly with MCP tools such as `ansys-thermal-vv` (`validate_thermal_deck`, `check_mesh_quality`, `run_mapdl_batch`, `inspect_rth_thermal`, `compute_gci_study`).

## Inspirations & Acknowledgments

Distilled and adapted for cryogenic/vacuum thermal FEM and SciML workflows with inspiration from:

- `femis-skill` — FEM verification discipline and hard mesh/solver gates
- [`HeshamFS/materials-simulation-skills`](https://github.com/HeshamFS/materials-simulation-skills) — structured computational-science skill packaging
- [`fhat-dev/fhat-methods`](https://github.com/fhat-dev/fhat-methods) — concise, non-bureaucratic verification methodology
- [`pymc-labs/agent-skills`](https://github.com/pymc-labs/agent-skills) — Bayesian MCMC / NUTS / SBC diagnostic rigor
- [`microsoft/discovery`](https://github.com/microsoft/discovery) — fail-closed separation between LLM preparation and deterministic verification tools

## License

Apache-2.0 — see [LICENSE](LICENSE).
