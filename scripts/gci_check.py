#!/usr/bin/env python3
"""Deterministic ASME V&V 20 / Celik Grid Convergence Index (GCI) validator.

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


def _require_finite(value: float, name: str) -> float:
    if not isinstance(value, (int, float)) or isinstance(value, bool) or not math.isfinite(value):
        raise ValueError(f"{name} must be a finite real number, got {value!r}")
    return float(value)


def _require_positive(value: float, name: str) -> float:
    v = _require_finite(value, name)
    if v <= 0.0:
        raise ValueError(f"{name} must be > 0, got {v!r}")
    return v


def _log_expm1(x: float) -> float:
    """Compute log(exp(x) - 1) accurately for all x > 0 without cancellation or overflow."""
    if x <= 0.0 or not math.isfinite(x):
        raise ValueError(f"log_expm1 requires finite x > 0, got {x!r}")
    if x < 50.0:
        return math.log(math.expm1(x))
    return x + math.log1p(-math.exp(-x))


def _solve_observed_order(r21: float, r32: float, eps21: float, eps32: float) -> float:
    """Solve Celik (2008) exact observed order p > 0 for monotonic convergence.

    Solves F(p) = p*ln(r21) + ln(expm1(p*ln(r32))) - ln(expm1(p*ln(r21))) - ln(|eps32/eps21|) = 0.
    For monotonic convergence (eps21 and eps32 same sign, and |eps32/eps21| > ln(r32)/ln(r21)),
    F(p) is strictly increasing on (0, +inf) with a unique positive root.
    """
    a = math.log(r21)
    b = math.log(r32)
    ratio = abs(eps32 / eps21)
    target = math.log(ratio)

    # Exact closed form when r21 == r32
    if abs(r21 - r32) <= 1e-12 * max(r21, r32):
        return target / a

    def f_obj(p: float) -> float:
        return p * a + _log_expm1(p * b) - _log_expm1(p * a) - target

    lo = 1e-12
    while f_obj(lo) >= 0.0:
        lo *= 0.1
        if lo < 1e-300:
            raise ValueError("Unable to bracket lower bound for observed order p")

    hi = max(1.0, target / b + 1.0)
    while f_obj(hi) <= 0.0:
        hi *= 2.0
        if hi > 1e6:
            raise ValueError("Observed order p exceeds upper bracket (1e6)")

    for _ in range(120):
        mid = 0.5 * (lo + hi)
        val = f_obj(mid)
        if abs(val) <= 1e-14 or (hi - lo) <= 1e-14 * max(1.0, abs(mid)):
            return mid
        if val < 0.0:
            lo = mid
        else:
            hi = mid

    return 0.5 * (lo + hi)


def _evaluate_triplet(
    h1: float,
    h2: float,
    h3: float,
    f1: float,
    f2: float,
    f3: float,
    *,
    min_r: float,
    fs: float,
    zero_eps: float,
    formal_order: Optional[float],
) -> Dict[str, Any]:
    r21 = h2 / h1
    r32 = h3 / h2
    eps21 = f2 - f1
    eps32 = f3 - f2
    equal_r = abs(r21 - r32) <= 1e-6 * max(r21, r32)
    r_crit = math.log(r21) / math.log(r32)

    result: Dict[str, Any] = {
        "h": [h1, h2, h3],
        "f": [f1, f2, f3],
        "r21": r21,
        "r32": r32,
        "equal_r": equal_r,
        "eps21": eps21,
        "eps32": eps32,
        "r_crit": r_crit,
        "reasons": [],
        "warnings": [],
    }

    if r21 < min_r:
        result["reasons"].append(f"Refinement ratio r21={r21:.6g} < min_r={min_r:.6g}")
    if r32 < min_r:
        result["reasons"].append(f"Refinement ratio r32={r32:.6g} < min_r={min_r:.6g}")

    if abs(eps21) <= zero_eps and abs(eps32) <= zero_eps:
        result["regime"] = "zero_signal"
        result["triplet_status"] = "INCONCLUSIVE"
        result["reasons"].append(
            f"All grid differences within zero_eps={zero_eps:g}; observed order p is undefined"
        )
        return result

    if abs(eps32) <= zero_eps and abs(eps21) > zero_eps:
        result["regime"] = "erratic"
        result["triplet_status"] = "FAIL"
        result["reasons"].append(
            "Coarse difference eps32 is zero while fine difference eps21 is non-zero (non-monotonic)"
        )
        return result

    if abs(eps21) <= zero_eps and abs(eps32) > zero_eps:
        result["regime"] = "saturated_fine"
        result["triplet_status"] = "INCONCLUSIVE"
        result["reasons"].append(
            "Fine difference eps21 is zero while eps32 is non-zero; observed order p -> infinity"
        )
        return result

    roache_r = eps21 / eps32
    result["roache_R"] = roache_r

    if roache_r < 0.0:
        result["regime"] = "oscillatory"
        result["triplet_status"] = "FAIL"
        result["reasons"].append(
            f"Oscillatory convergence detected: Roache R={roache_r:.6g} < 0"
        )
        return result

    if roache_r >= r_crit:
        result["regime"] = "divergent"
        result["triplet_status"] = "FAIL"
        result["reasons"].append(
            f"Divergent or zero-order behavior: Roache R={roache_r:.6g} >= R_crit={r_crit:.6g}"
        )
        return result

    result["regime"] = "monotonic_convergent"
    p_obs = _solve_observed_order(r21, r32, eps21, eps32)
    result["p_obs"] = p_obs

    x21 = p_obs * math.log(r21)
    x32 = p_obs * math.log(r32)

    if x21 > 700.0:
        f_ext21 = f1
        gci_fine_abs = 0.0
    else:
        denom21 = math.expm1(x21)
        f_ext21 = f1 - eps21 / denom21
        gci_fine_abs = fs * abs(eps21) / denom21

    if x32 > 700.0:
        gci_med_abs = 0.0
    else:
        denom32 = math.expm1(x32)
        gci_med_abs = fs * abs(eps32) / denom32

    result["f_ext21"] = f_ext21
    result["gci_fine_abs"] = gci_fine_abs
    result["gci_med_abs"] = gci_med_abs

    if abs(f1) > zero_eps:
        ea21 = abs(eps21 / f1)
        gci_fine_rel = gci_fine_abs / abs(f1)
        result["ea21"] = ea21
        result["gci_fine_rel"] = gci_fine_rel
        result["gci_fine_pct"] = 100.0 * gci_fine_rel
    else:
        result["ea21"] = None
        result["gci_fine_rel"] = None
        result["gci_fine_pct"] = None
        result["warnings"].append("f1 is near zero; relative GCI is undefined, use gci_fine_abs")

    if abs(f2) > zero_eps:
        ea32 = abs(eps32 / f2)
        gci_med_rel = gci_med_abs / abs(f2)
        result["ea32"] = ea32
        result["gci_med_rel"] = gci_med_rel
        result["gci_med_pct"] = 100.0 * gci_med_rel
    else:
        result["ea32"] = None
        result["gci_med_rel"] = None
        result["gci_med_pct"] = None
        result["warnings"].append("f2 is near zero; medium relative GCI is undefined")

    if abs(f_ext21) > zero_eps:
        result["e_ext21"] = abs((f_ext21 - f1) / f_ext21)
    else:
        result["e_ext21"] = None

    # Compute textbook AR and document its algebraic degeneracy to |f1/f2|
    gci_fine_rel = result["gci_fine_rel"]
    gci_med_rel = result["gci_med_rel"]
    if (
        gci_fine_rel is not None
        and gci_med_rel is not None
        and gci_fine_rel > 0.0
        and x21 <= 700.0
        and abs(f2) > zero_eps
    ):
        ar_obs = gci_med_rel / (math.exp(x21) * gci_fine_rel)
        f1_over_f2_abs = abs(f1 / f2)
        result["ar_observed"] = ar_obs
        result["f1_over_f2_abs"] = f1_over_f2_abs
        result["ar_matches_f1_over_f2"] = abs(ar_obs - f1_over_f2_abs) <= 1e-9 * max(1.0, f1_over_f2_abs)
    else:
        result["ar_observed"] = None
        result["f1_over_f2_abs"] = abs(f1 / f2) if abs(f2) > zero_eps else None
        result["ar_matches_f1_over_f2"] = None

    result["ar_degeneracy_note"] = (
        "For 3 grids solved for p_obs, AR = GCI_32 / (r21^p_obs * GCI_21) algebraically "
        "degenerates to |f1/f2| and does NOT prove asymptotic convergence. Confirm with "
        "--formal-order and/or a 4th grid."
    )

    if formal_order is not None:
        xf21 = formal_order * math.log(r21)
        xf32 = formal_order * math.log(r32)
        result["p_formal"] = formal_order
        result["p_obs_vs_formal_rel_err"] = abs(p_obs - formal_order) / formal_order
        if (
            result["ea21"] is not None
            and result["ea32"] is not None
            and result["ea21"] > 0.0
            and xf21 <= 700.0
            and xf32 <= 700.0
        ):
            gci21_f = fs * result["ea21"] / math.expm1(xf21)
            gci32_f = fs * result["ea32"] / math.expm1(xf32)
            result["ar_formal"] = gci32_f / (math.exp(xf21) * gci21_f)
        else:
            result["ar_formal"] = None

    result["triplet_status"] = "FAIL" if result["reasons"] else "PASS"
    return result


def evaluate_gci(
    h_values: Sequence[float],
    f_values: Sequence[float],
    *,
    min_r: float = 1.3,
    fs: float = 1.25,
    formal_order: Optional[float] = None,
    formal_tol: float = 0.25,
    max_gci_pct: Optional[float] = None,
    zero_eps: float = 1e-12,
    strict_asymptotic: bool = False,
) -> Dict[str, Any]:
    """Run ASME V&V 20 / Celik GCI validation on 3+ grids ordered fine to coarse."""
    if len(h_values) < 3 or len(f_values) < 3:
        raise ValueError("At least 3 grid levels (fine to coarse) are required")
    if len(h_values) != len(f_values):
        raise ValueError(f"Length mismatch: got {len(h_values)} h values and {len(f_values)} f values")

    hs = [_require_positive(v, f"h[{i}]") for i, v in enumerate(h_values)]
    fs_vals = [_require_finite(v, f"f[{i}]") for i, v in enumerate(f_values)]
    _require_finite(min_r, "min_r")
    if min_r <= 1.0:
        raise ValueError(f"min_r must be > 1.0, got {min_r!r}")
    _require_positive(fs, "fs")
    _require_positive(formal_tol, "formal_tol")
    if zero_eps < 0.0 or not math.isfinite(zero_eps):
        raise ValueError(f"zero_eps must be finite and >= 0, got {zero_eps!r}")
    if formal_order is not None:
        _require_positive(formal_order, "formal_order")
    if max_gci_pct is not None:
        _require_positive(max_gci_pct, "max_gci_pct")

    for i in range(len(hs) - 1):
        if hs[i] >= hs[i + 1]:
            raise ValueError(
                f"Grid spacings h must be strictly increasing (fine to coarse): "
                f"h[{i}]={hs[i]} >= h[{i + 1}]={hs[i + 1]}"
            )

    triplets: List[Dict[str, Any]] = []
    for i in range(len(hs) - 2):
        triplets.append(
            _evaluate_triplet(
                hs[i],
                hs[i + 1],
                hs[i + 2],
                fs_vals[i],
                fs_vals[i + 1],
                fs_vals[i + 2],
                min_r=min_r,
                fs=fs,
                zero_eps=zero_eps,
                formal_order=formal_order,
            )
        )

    primary = triplets[0]
    reasons: List[str] = list(primary["reasons"])
    warnings: List[str] = list(primary["warnings"])
    status = primary["triplet_status"]

    # Check additional triplets if >= 4 grids were supplied
    order_drift_rel: Optional[float] = None
    four_grid_asymptotic_confirmed = False
    if len(triplets) >= 2 and status == "PASS":
        coarse_t = triplets[1]
        if coarse_t["triplet_status"] != "PASS":
            msg = (
                f"Coarser triplet (2,3,4) did not pass monotonically ({coarse_t['regime']}); "
                "4-grid asymptotic confirmation not established"
            )
            if strict_asymptotic:
                reasons.append(msg)
                status = "FAIL"
            else:
                warnings.append(msg)
        else:
            p123 = primary["p_obs"]
            p234 = coarse_t["p_obs"]
            order_drift_rel = abs(p123 - p234) / max(abs(p123), 1e-12)
            if order_drift_rel <= formal_tol:
                four_grid_asymptotic_confirmed = True
            else:
                msg = (
                    f"4-grid observed order drift {order_drift_rel:.3%} exceeds "
                    f"tolerance {formal_tol:.3%} (p_123={p123:.4g}, p_234={p234:.4g})"
                )
                if strict_asymptotic:
                    reasons.append(msg)
                    status = "FAIL"
                else:
                    warnings.append(msg)

    # Non-degenerate asymptotic verification logic
    formal_order_confirmed = False
    if status == "PASS":
        if formal_order is not None:
            rel_err = primary["p_obs_vs_formal_rel_err"]
            if rel_err <= formal_tol:
                formal_order_confirmed = True
            else:
                msg = (
                    f"Observed order p_obs={primary['p_obs']:.4g} deviates from formal order "
                    f"p_formal={formal_order:.4g} by {rel_err:.2%} (> {formal_tol:.2%}); "
                    "asymptotic range not confirmed"
                )
                if strict_asymptotic:
                    reasons.append(msg)
                    status = "FAIL"
                else:
                    warnings.append(msg)
        elif not four_grid_asymptotic_confirmed:
            if primary["equal_r"]:
                msg = (
                    "Equal-r 3-grid AR = GCI_32/(r^p*GCI_21) algebraically degenerates to |f1/f2| "
                    "and does NOT prove asymptotic convergence; supply --formal-order and/or a 4th grid"
                )
            else:
                msg = (
                    "3-grid AR algebraically degenerates to |f1/f2| when p is fitted from the same "
                    "3 grids; supply --formal-order and/or a 4th grid to confirm asymptotic range"
                )
            if strict_asymptotic:
                reasons.append(msg)
                status = "FAIL"
            else:
                warnings.append(msg)

    if status != "FAIL" and max_gci_pct is not None:
        gci_pct = primary.get("gci_fine_pct")
        if gci_pct is None:
            reasons.append("Cannot check --max-gci-pct because f1 is near zero (relative GCI undefined)")
            status = "INCONCLUSIVE"
        elif gci_pct > max_gci_pct:
            reasons.append(f"GCI_fine={gci_pct:.4g}% exceeds --max-gci-pct={max_gci_pct:.4g}%")
            status = "FAIL"

    if status == "PASS" and warnings:
        status = "WARN"

    return {
        "validator": "gci_check",
        "status": status,
        "reasons": reasons,
        "warnings": warnings,
        "inputs": {
            "h": hs,
            "f": fs_vals,
            "n_grids": len(hs),
            "min_r": min_r,
            "fs": fs,
            "formal_order": formal_order,
            "formal_tol": formal_tol,
            "max_gci_pct": max_gci_pct,
            "strict_asymptotic": strict_asymptotic,
        },
        "metrics": {
            "primary_triplet": {k: v for k, v in primary.items() if k not in ("reasons", "warnings")},
            "all_triplets": [{k: v for k, v in t.items() if k not in ("reasons", "warnings")} for t in triplets],
            "formal_order_confirmed": formal_order_confirmed,
            "four_grid_asymptotic_confirmed": four_grid_asymptotic_confirmed,
            "asymptotic_order_drift_rel": order_drift_rel,
            "asymptotic_confirmed": formal_order_confirmed or four_grid_asymptotic_confirmed,
        },
    }


def _cells_to_h(cells: Sequence[float], dim: int) -> List[float]:
    if dim not in (1, 2, 3):
        raise ValueError(f"dim must be 1, 2, or 3, got {dim!r}")
    out: List[float] = []
    for i, n in enumerate(cells):
        nv = _require_positive(n, f"cells[{i}]")
        out.append(nv ** (-1.0 / float(dim)))
    return out


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "ASME V&V 20 / Celik GCI validator (fine-to-coarse ordering). "
            "Exit codes: 0=PASS/WARN, 1=FAIL, 2=INCONCLUSIVE."
        )
    )
    size_group = parser.add_mutually_exclusive_group(required=True)
    size_group.add_argument(
        "--h",
        type=float,
        nargs="+",
        help="Characteristic grid spacings h_1 < h_2 < h_3 [...] (fine to coarse)",
    )
    size_group.add_argument(
        "--cells",
        type=float,
        nargs="+",
        help="Element counts N_1 > N_2 > N_3 [...] (fine to coarse); converted via h = N^(-1/dim)",
    )
    parser.add_argument("--dim", type=int, default=3, choices=[1, 2, 3], help="Spatial dimension for --cells (default: 3)")
    parser.add_argument("--f", type=float, nargs="+", required=True, help="QoI values f_1 f_2 f_3 [...] (fine to coarse)")
    parser.add_argument("--min-r", type=float, default=1.3, help="Minimum grid refinement ratio (default: 1.3)")
    parser.add_argument("--fs", type=float, default=1.25, help="GCI safety factor F_s (default: 1.25)")
    parser.add_argument("--formal-order", type=float, default=None, help="Formal order p_formal for non-degenerate asymptotic check")
    parser.add_argument("--formal-tol", type=float, default=0.25, help="Relative tolerance on |p_obs - p_formal|/p_formal (default: 0.25)")
    parser.add_argument("--max-gci-pct", type=float, default=None, help="Optional hard ceiling on GCI_fine in percent")
    parser.add_argument("--zero-eps", type=float, default=1e-12, help="Zero-difference threshold (default: 1e-12)")
    parser.add_argument(
        "--strict-asymptotic",
        action="store_true",
        help="Require confirmed asymptotic range: promote formal-order mismatch, failed/unconfirmed 4-grid check, or uncorroborated 3-grid AR from WARN to FAIL",
    )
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
        hs = args.h if args.h is not None else _cells_to_h(args.cells, args.dim)
        report = evaluate_gci(
            hs,
            args.f,
            min_r=args.min_r,
            fs=args.fs,
            formal_order=args.formal_order,
            formal_tol=args.formal_tol,
            max_gci_pct=args.max_gci_pct,
            zero_eps=args.zero_eps,
            strict_asymptotic=args.strict_asymptotic,
        )
    except ValueError as exc:
        report = {
            "validator": "gci_check",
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
