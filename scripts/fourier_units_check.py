#!/usr/bin/env python3
"""Deterministic thermal diffusivity, Fourier, Biot, and unit-system sanity validator.

Supports SI (m, kg, s, K, W, J) and mm-tonne-s (mm, tonne, s, K, mW, mJ).
Stdlib-only. Zero external dependencies, zero network/shell calls.
Exit codes: 0 = PASS or WARN, 1 = FAIL, 2 = INCONCLUSIVE.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from typing import Any, Dict, List, Optional, Sequence

EXIT_CODES = {
    "PASS": 0,
    "WARN": 0,
    "FAIL": 1,
    "INCONCLUSIVE": 2,
}

# Physical sanity envelopes for solid engineering/cryogenic materials (1 K - 400 K):
# - SI: rho in [50, 25000] kg/m^3; cp in [1e-3, 1.5e4] J/(kg*K) (Debye T^3 metals at 1-4 K reach ~1e-2..1e-1)
# - mm-tonne-s: rho_mm = rho_SI * 1e-12 tonne/mm^3; cp_mm = cp_SI * 1e6 mJ/(tonne*K);
#               k_mm = k_SI mW/(mm*K) (numerically identical!).
UNIT_ENVELOPES: Dict[str, Dict[str, Any]] = {
    "si": {
        "length_unit": "m",
        "mass_unit": "kg",
        "alpha_unit": "m^2/s",
        "alpha_to_si": 1.0,
        "rho_min": 50.0,
        "rho_max": 25000.0,
        "cp_min_cryo": 1e-3,
        "cp_min_warm": 50.0,
        "cp_max": 1.5e4,
        "k_min": 1e-4,
        "k_max": 2.5e4,
    },
    "mm-tonne-s": {
        "length_unit": "mm",
        "mass_unit": "tonne",
        "alpha_unit": "mm^2/s",
        "alpha_to_si": 1e-6,
        "rho_min": 5e-11,
        "rho_max": 2.5e-8,
        "cp_min_cryo": 1e3,
        "cp_min_warm": 5e7,
        "cp_max": 1.5e10,
        "k_min": 1e-4,
        "k_max": 2.5e4,
    },
}


def _require_finite(value: float, name: str) -> float:
    if not isinstance(value, (int, float)) or isinstance(value, bool) or not math.isfinite(value):
        raise ValueError(f"{name} must be a finite real number, got {value!r}")
    return float(value)


def _require_positive(value: float, name: str) -> float:
    v = _require_finite(value, name)
    if v <= 0.0:
        raise ValueError(f"{name} must be > 0, got {v!r}")
    return v


def _require_non_negative(value: float, name: str) -> float:
    v = _require_finite(value, name)
    if v < 0.0:
        raise ValueError(f"{name} must be >= 0, got {v!r}")
    return v


def evaluate_fourier_units(
    *,
    unit_system: str,
    k: float,
    rho: float,
    cp: float,
    dt: Optional[float] = None,
    dx: Optional[float] = None,
    length: Optional[float] = None,
    h_conv: Optional[float] = None,
    mass: Optional[float] = None,
    volume: Optional[float] = None,
    mass_tol_pct: float = 1.0,
    temp_k: Optional[float] = None,
    element_order: str = "quadratic",
    scheme: str = "implicit",
    dim: int = 3,
    max_fo_domain: float = 0.1,
) -> Dict[str, Any]:
    """Check thermal diffusivity, Fourier/Biot numbers, mass-volume consistency, and unit sanity."""
    if unit_system not in UNIT_ENVELOPES:
        raise ValueError(f"Unsupported unit_system {unit_system!r}; choose from {sorted(UNIT_ENVELOPES)}")
    if element_order not in ("quadratic", "linear"):
        raise ValueError(f"Unsupported element_order {element_order!r}")
    if scheme not in ("implicit", "explicit"):
        raise ValueError(f"Unsupported scheme {scheme!r}")
    if dim not in (1, 2, 3):
        raise ValueError(f"dim must be 1, 2, or 3, got {dim!r}")

    k = _require_positive(k, "k")
    rho = _require_positive(rho, "rho")
    cp = _require_positive(cp, "cp")
    _require_positive(mass_tol_pct, "mass_tol_pct")
    _require_positive(max_fo_domain, "max_fo_domain")

    if dt is not None:
        dt = _require_positive(dt, "dt")
    if dx is not None:
        dx = _require_positive(dx, "dx")
    if length is not None:
        length = _require_positive(length, "length")
    if h_conv is not None:
        h_conv = _require_non_negative(h_conv, "h_conv")
    if temp_k is not None:
        temp_k = _require_positive(temp_k, "temp_k")
    if (mass is None) != (volume is None):
        raise ValueError("--mass and --volume must be supplied together for 1g/mass sanity check")
    if mass is not None and volume is not None:
        mass = _require_positive(mass, "mass")
        volume = _require_positive(volume, "volume")

    env = UNIT_ENVELOPES[unit_system]
    reasons: List[str] = []
    warnings: List[str] = []

    # 1. Unit-system sanity checks for rho, cp, k
    if rho < env["rho_min"] or rho > env["rho_max"]:
        hint = ""
        if unit_system == "si" and rho < 1e-4:
            hint = " (looks like mm-tonne-s tonne/mm^3 entered into an SI deck!)"
        elif unit_system == "mm-tonne-s" and rho > 1e-2:
            hint = " (looks like SI kg/m^3 entered into a mm-tonne-s deck!)"
        reasons.append(
            f"Density rho={rho:.6g} outside {unit_system} solid range "
            f"[{env['rho_min']:.3g}, {env['rho_max']:.3g}]{hint}"
        )

    cp_min = env["cp_min_warm"] if (temp_k is not None and temp_k >= 200.0) else env["cp_min_cryo"]
    if cp < cp_min or cp > env["cp_max"]:
        hint = ""
        if unit_system == "si" and cp > 1e5:
            hint = " (looks like mm-tonne-s mJ/(tonne*K) entered into an SI deck!)"
        elif unit_system == "mm-tonne-s" and cp < 1e3:
            hint = " (looks like SI J/(kg*K) entered into a mm-tonne-s deck without 1e6 scaling!)"
        reasons.append(
            f"Specific heat cp={cp:.6g} outside {unit_system} range "
            f"[{cp_min:.3g}, {env['cp_max']:.3g}]{hint}"
        )

    if k < env["k_min"] or k > env["k_max"]:
        warnings.append(
            f"Conductivity k={k:.6g} outside typical solid range "
            f"[{env['k_min']:.3g}, {env['k_max']:.3g}]"
        )

    # 2. Thermal diffusivity
    volumetric_cp = rho * cp
    alpha = k / volumetric_cp
    alpha_si = alpha * env["alpha_to_si"]

    metrics: Dict[str, Any] = {
        "unit_system": unit_system,
        "volumetric_heat_capacity": volumetric_cp,
        "alpha": alpha,
        "alpha_unit": env["alpha_unit"],
        "alpha_m2_per_s": alpha_si,
    }

    # 3. 1g / Mass-volume sanity check
    if mass is not None and volume is not None:
        computed_mass = rho * volume
        rel_mass_err_pct = 100.0 * abs(computed_mass - mass) / mass
        metrics["mass_check"] = {
            "expected_mass": mass,
            "computed_mass_rho_v": computed_mass,
            "mass_unit": env["mass_unit"],
            "rel_error_pct": rel_mass_err_pct,
            "tol_pct": mass_tol_pct,
        }
        if rel_mass_err_pct > mass_tol_pct:
            reasons.append(
                f"Mass-volume sanity check failed: rho*V={computed_mass:.6g} vs "
                f"expected mass={mass:.6g} (error {rel_mass_err_pct:.4g}% > {mass_tol_pct:.4g}%)"
            )

    # 4. Element Fourier number (coarse-mesh oscillation lower bound + explicit stability)
    if dt is not None and dx is not None:
        fo_elem = alpha * dt / (dx * dx)
        fo_elem_min = 0.10 if element_order == "quadratic" else 0.25
        fo_explicit_max = 1.0 / (2.0 * float(dim))
        metrics["fourier_elem"] = {
            "Fo_dx": fo_elem,
            "lower_oscillation_bound": fo_elem_min,
            "recommended_min_dt_for_dx_s": fo_elem_min * dx * dx / alpha,
            "recommended_max_dx_for_dt": math.sqrt(alpha * dt / fo_elem_min),
            "element_order": element_order,
        }
        if scheme == "explicit":
            metrics["fourier_elem"]["explicit_stability_limit"] = fo_explicit_max
            if fo_elem > fo_explicit_max:
                reasons.append(
                    f"Explicit stability violated: Fo_dx={fo_elem:.6g} > 1/(2*dim)={fo_explicit_max:.6g}"
                )
        if fo_elem < fo_elem_min:
            warnings.append(
                f"Element Fourier number Fo_dx={fo_elem:.6g} < lower coarse-mesh oscillation limit "
                f"{fo_elem_min:.3g} ({element_order} elements); risk of spatial temperature undershoot "
                "— refine dx near thermal fronts rather than blindly coarsening dt"
            )

    # 5. Domain Fourier number (upper temporal accuracy bound)
    if dt is not None and length is not None:
        tau_diff = (length * length) / alpha
        fo_domain = dt / tau_diff
        metrics["fourier_domain"] = {
            "Fo_L": fo_domain,
            "tau_diff_s": tau_diff,
            "warn_bound": max_fo_domain,
            "fail_bound": 1.0,
        }
        if fo_domain > 1.0:
            reasons.append(
                f"Domain Fourier number Fo_L={fo_domain:.6g} > 1.0: time step dt={dt:.6g} s "
                f"exceeds thermal diffusion timescale tau_diff={tau_diff:.6g} s"
            )
        elif fo_domain > max_fo_domain:
            warnings.append(
                f"Domain Fourier number Fo_L={fo_domain:.6g} > {max_fo_domain:.3g}: "
                f"dt={dt:.6g} s is large relative to tau_diff={tau_diff:.6g} s "
                "(implicit stability != accuracy)"
            )

    # 6. Biot number
    if h_conv is not None and length is not None:
        biot = (h_conv * length) / k
        if biot < 0.1:
            biot_regime = "thermally_thin"
        elif biot <= 10.0:
            biot_regime = "mixed_conduction_surface"
        else:
            biot_regime = "conduction_limited"
        metrics["biot"] = {
            "Bi": biot,
            "regime": biot_regime,
        }

    status = "FAIL" if reasons else ("WARN" if warnings else "PASS")

    return {
        "validator": "fourier_units_check",
        "status": status,
        "reasons": reasons,
        "warnings": warnings,
        "inputs": {
            "unit_system": unit_system,
            "k": k,
            "rho": rho,
            "cp": cp,
            "dt": dt,
            "dx": dx,
            "length": length,
            "h_conv": h_conv,
            "mass": mass,
            "volume": volume,
            "temp_k": temp_k,
            "element_order": element_order,
            "scheme": scheme,
            "dim": dim,
            "max_fo_domain": max_fo_domain,
        },
        "metrics": metrics,
    }


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Thermal diffusivity, Fourier, Biot, and SI vs mm-tonne-s unit sanity validator. "
            "Exit codes: 0=PASS/WARN, 1=FAIL, 2=INCONCLUSIVE."
        )
    )
    parser.add_argument(
        "--unit-system",
        choices=["si", "mm-tonne-s"],
        default="si",
        help="Consistent unit system (default: si)",
    )
    parser.add_argument("--k", type=float, required=True, help="Thermal conductivity (W/(m*K) or mW/(mm*K))")
    parser.add_argument("--rho", type=float, required=True, help="Density (kg/m^3 in SI or tonne/mm^3 in mm-tonne-s)")
    parser.add_argument("--cp", type=float, required=True, help="Specific heat (J/(kg*K) in SI or mJ/(tonne*K) in mm-tonne-s)")
    parser.add_argument("--dt", type=float, default=None, help="Time step dt (s)")
    parser.add_argument("--dx", type=float, default=None, help="Local element spacing dx (m or mm)")
    parser.add_argument("--length", type=float, default=None, help="Characteristic domain length L (m or mm)")
    parser.add_argument("--h-conv", type=float, default=None, help="Surface convection or contact conductance h (W/(m^2*K) or mW/(mm^2*K))")
    parser.add_argument("--mass", type=float, default=None, help="Expected part mass (kg in SI or tonne in mm-tonne-s)")
    parser.add_argument("--volume", type=float, default=None, help="CAD/mesh volume (m^3 in SI or mm^3 in mm-tonne-s)")
    parser.add_argument("--mass-tol-pct", type=float, default=1.0, help="Tolerance on |rho*V - mass|/mass in %% (default: 1.0)")
    parser.add_argument("--temp-k", type=float, default=None, help="Operating temperature in Kelvin (tightens warm cp lower bound for T >= 200 K)")
    parser.add_argument("--element-order", choices=["quadratic", "linear"], default="quadratic", help="Thermal element order (default: quadratic)")
    parser.add_argument("--scheme", choices=["implicit", "explicit"], default="implicit", help="Time integration scheme (default: implicit)")
    parser.add_argument("--dim", type=int, default=3, choices=[1, 2, 3], help="Spatial dimension for explicit stability bound (default: 3)")
    parser.add_argument("--max-fo-domain", type=float, default=0.1, help="WARN bound for domain Fourier number Fo_L (default: 0.1)")
    return parser


def _reject_nonfinite_cli_tokens(argv: Sequence[str]) -> None:
    nonfinite = {"nan", "+nan", "-nan", "inf", "+inf", "-inf", "infinity", "+infinity", "-infinity"}
    for tok in argv:
        val = tok.split("=", 1)[1] if tok.startswith("--") and "=" in tok else tok
        if val.strip().lower() in nonfinite:
            raise ValueError(f"Non-finite numeric value is forbidden (must be finite): {tok!r}")


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = _build_parser()
    raw_argv = list(sys.argv[1:] if argv is None else argv)
    try:
        _reject_nonfinite_cli_tokens(raw_argv)
        args = parser.parse_args(raw_argv)
        report = evaluate_fourier_units(
            unit_system=args.unit_system,
            k=args.k,
            rho=args.rho,
            cp=args.cp,
            dt=args.dt,
            dx=args.dx,
            length=args.length,
            h_conv=args.h_conv,
            mass=args.mass,
            volume=args.volume,
            mass_tol_pct=args.mass_tol_pct,
            temp_k=args.temp_k,
            element_order=args.element_order,
            scheme=args.scheme,
            dim=args.dim,
            max_fo_domain=args.max_fo_domain,
        )
    except ValueError as exc:
        report = {
            "validator": "fourier_units_check",
            "status": "FAIL",
            "reasons": [f"Input validation error: {exc}"],
            "warnings": [],
            "inputs": {},
            "metrics": {},
        }
    print(json.dumps(report, indent=2, sort_keys=True))
    return EXIT_CODES[report["status"]]


if __name__ == "__main__":
    sys.exit(main())
