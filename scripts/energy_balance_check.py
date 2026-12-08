#!/usr/bin/env python3
"""Deterministic steady and transient thermal energy-balance validator.

Stdlib-only. Zero external dependencies, zero network/shell calls.
Exit codes: 0 = PASS or WARN, 1 = FAIL, 2 = INCONCLUSIVE.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import pathlib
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


def _require_non_negative(value: float, name: str) -> float:
    v = _require_finite(value, name)
    if v < 0.0:
        raise ValueError(f"{name} must be >= 0, got {v!r}")
    return v


def _validate_safe_file_path(raw_path: str, base_dir: Optional[str] = None) -> pathlib.Path:
    if not raw_path or "\x00" in raw_path:
        raise ValueError("Invalid file path: empty or contains NUL byte")
    pure = pathlib.PurePath(raw_path)
    if ".." in pure.parts:
        raise ValueError(f"Path traversal ('..') is forbidden: {raw_path!r}")

    resolved = pathlib.Path(raw_path).resolve(strict=False)
    if base_dir is not None:
        if not base_dir or "\x00" in base_dir:
            raise ValueError("Invalid base_dir")
        base_pure = pathlib.PurePath(base_dir)
        if ".." in base_pure.parts:
            raise ValueError(f"Path traversal ('..') in base_dir is forbidden: {base_dir!r}")
        base_resolved = pathlib.Path(base_dir).resolve(strict=True)
        try:
            resolved.relative_to(base_resolved)
        except ValueError as exc:
            raise ValueError(
                f"File path {str(resolved)!r} escapes base_dir {str(base_resolved)!r}"
            ) from exc

    if not resolved.exists():
        raise ValueError(f"CSV file does not exist: {raw_path!r}")
    if not resolved.is_file():
        raise ValueError(f"Path is not a regular file: {raw_path!r}")
    if resolved.stat().st_size == 0:
        raise ValueError(f"CSV file is empty: {raw_path!r}")
    return resolved


def evaluate_steady(
    *,
    q_in: Optional[Sequence[float]] = None,
    q_out: Optional[Sequence[float]] = None,
    fluxes: Optional[Sequence[float]] = None,
    rel_tol: float = 1e-3,
    rel_warn: float = 1e-4,
    abs_tol: Optional[float] = None,
    abs_warn: Optional[float] = None,
) -> Dict[str, Any]:
    """Evaluate steady-state heat conservation: sum(Q_in) - sum(Q_out) == 0."""
    _require_non_negative(rel_tol, "rel_tol")
    _require_non_negative(rel_warn, "rel_warn")
    if rel_warn > rel_tol:
        raise ValueError(f"rel_warn ({rel_warn}) cannot exceed rel_tol ({rel_tol})")
    if abs_tol is not None:
        _require_non_negative(abs_tol, "abs_tol")
    if abs_warn is not None:
        _require_non_negative(abs_warn, "abs_warn")
        if abs_tol is not None and abs_warn > abs_tol:
            raise ValueError(f"abs_warn ({abs_warn}) cannot exceed abs_tol ({abs_tol})")

    if fluxes is not None:
        if q_in is not None or q_out is not None:
            raise ValueError("Specify either --fluxes OR --q-in/--q-out, not both")
        if len(fluxes) == 0:
            raise ValueError("fluxes cannot be empty")
        vals = [_require_finite(v, f"fluxes[{i}]") for i, v in enumerate(fluxes)]
        sum_in = math.fsum(v for v in vals if v > 0.0)
        sum_out = math.fsum(-v for v in vals if v < 0.0)
        imbalance = math.fsum(vals)
        q_scale = max(sum_in, sum_out)
        inputs_dict: Dict[str, Any] = {"mode": "steady", "fluxes": vals}
    else:
        if not q_in and not q_out:
            raise ValueError("Provide --q-in and/or --q-out, or --fluxes")
        in_vals = [_require_finite(v, f"q_in[{i}]") for i, v in enumerate(q_in or [])]
        out_vals = [_require_finite(v, f"q_out[{i}]") for i, v in enumerate(q_out or [])]
        sum_in = math.fsum(in_vals)
        sum_out = math.fsum(out_vals)
        imbalance = sum_in - sum_out
        q_scale = max(math.fsum(abs(v) for v in in_vals), math.fsum(abs(v) for v in out_vals))
        inputs_dict = {"mode": "steady", "q_in": in_vals, "q_out": out_vals}

    abs_imbalance = abs(imbalance)
    rel_imbalance: Optional[float] = (abs_imbalance / q_scale) if q_scale > 0.0 else None

    reasons: List[str] = []
    warnings: List[str] = []

    if abs_tol is not None and abs_imbalance > abs_tol:
        reasons.append(f"Absolute imbalance {abs_imbalance:.6g} W exceeds abs_tol={abs_tol:.6g} W")

    if rel_imbalance is not None:
        if rel_imbalance > rel_tol:
            reasons.append(f"Relative imbalance {rel_imbalance:.6g} exceeds rel_tol={rel_tol:.6g}")
        elif rel_imbalance > rel_warn:
            warnings.append(
                f"Relative imbalance {rel_imbalance:.6g} exceeds rel_warn={rel_warn:.6g} "
                f"(within rel_tol={rel_tol:.6g})"
            )
    else:
        zero_floor = abs_tol if abs_tol is not None else 1e-12
        if abs_imbalance > zero_floor:
            reasons.append(f"Zero-scale imbalance {abs_imbalance:.6g} W exceeds {zero_floor:.6g} W")

    if abs_warn is not None and abs_imbalance > abs_warn and not reasons:
        warnings.append(f"Absolute imbalance {abs_imbalance:.6g} W exceeds abs_warn={abs_warn:.6g} W")

    status = "FAIL" if reasons else ("WARN" if warnings else "PASS")

    return {
        "validator": "energy_balance_check",
        "status": status,
        "reasons": reasons,
        "warnings": warnings,
        "inputs": {
            **inputs_dict,
            "rel_tol": rel_tol,
            "rel_warn": rel_warn,
            "abs_tol": abs_tol,
            "abs_warn": abs_warn,
        },
        "metrics": {
            "sum_q_in_w": sum_in,
            "sum_q_out_w": sum_out,
            "imbalance_w": imbalance,
            "abs_imbalance_w": abs_imbalance,
            "q_scale_w": q_scale,
            "rel_imbalance": rel_imbalance,
            "rel_imbalance_pct": (100.0 * rel_imbalance) if rel_imbalance is not None else None,
        },
    }


def _parse_float_cell(raw: Optional[str], col: str, row_idx: int) -> float:
    if raw is None or raw.strip() == "":
        raise ValueError(f"Missing value in column {col!r} at data row {row_idx}")
    try:
        val = float(raw.strip())
    except ValueError as exc:
        raise ValueError(f"Non-numeric value {raw!r} in column {col!r} at data row {row_idx}") from exc
    return _require_finite(val, f"{col}[row {row_idx}]")


def evaluate_transient_csv(
    csv_path: str,
    *,
    base_dir: Optional[str] = None,
    t_col: str = "t",
    p_in_col: str = "p_in",
    q_out_col: str = "q_out",
    h_col: str = "h",
    dhdt_col: str = "dh_dt",
    rel_tol: float = 1e-3,
    rel_warn: float = 1e-4,
    abs_power_tol: Optional[float] = None,
    max_window_power_tol: Optional[float] = None,
) -> Dict[str, Any]:
    """Evaluate transient integral and per-step energy balance: P_in - Q_out - dH/dt == 0."""
    _require_non_negative(rel_tol, "rel_tol")
    _require_non_negative(rel_warn, "rel_warn")
    if rel_warn > rel_tol:
        raise ValueError(f"rel_warn ({rel_warn}) cannot exceed rel_tol ({rel_tol})")
    if abs_power_tol is not None:
        _require_non_negative(abs_power_tol, "abs_power_tol")
    if max_window_power_tol is not None:
        _require_non_negative(max_window_power_tol, "max_window_power_tol")

    resolved = _validate_safe_file_path(csv_path, base_dir=base_dir)

    t_vals: List[float] = []
    p_in_vals: List[float] = []
    q_out_vals: List[float] = []
    h_vals: List[float] = []
    dhdt_vals: List[float] = []

    with resolved.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None:
            raise ValueError("CSV file has no header row")
        fields = {name.strip() for name in reader.fieldnames if name is not None}
        for req in (t_col, p_in_col, q_out_col):
            if req not in fields:
                raise ValueError(f"Required column {req!r} not found in CSV header {sorted(fields)}")

        has_h = h_col in fields
        has_dhdt = dhdt_col in fields
        if not has_h and not has_dhdt:
            raise ValueError(
                f"CSV must contain either enthalpy column {h_col!r} or rate column {dhdt_col!r}"
            )
        storage_mode = "enthalpy_h" if has_h else "rate_dh_dt"

        for row_idx, row in enumerate(reader, start=1):
            cleaned = {(k.strip() if k is not None else ""): v for k, v in row.items()}
            t_v = _parse_float_cell(cleaned.get(t_col), t_col, row_idx)
            p_v = _parse_float_cell(cleaned.get(p_in_col), p_in_col, row_idx)
            q_v = _parse_float_cell(cleaned.get(q_out_col), q_out_col, row_idx)
            if t_vals and t_v <= t_vals[-1]:
                raise ValueError(
                    f"Time column {t_col!r} must be strictly increasing: "
                    f"row {row_idx} has t={t_v} <= previous t={t_vals[-1]}"
                )
            t_vals.append(t_v)
            p_in_vals.append(p_v)
            q_out_vals.append(q_v)
            if storage_mode == "enthalpy_h":
                h_vals.append(_parse_float_cell(cleaned.get(h_col), h_col, row_idx))
            else:
                dhdt_vals.append(_parse_float_cell(cleaned.get(dhdt_col), dhdt_col, row_idx))

    if len(t_vals) < 2:
        raise ValueError(f"Transient CSV requires at least 2 rows, got {len(t_vals)}")

    e_in_steps: List[float] = []
    e_out_steps: List[float] = []
    abs_e_in_steps: List[float] = []
    abs_e_out_steps: List[float] = []
    dh_steps: List[float] = []
    window_res_powers: List[float] = []
    worst_window_power = -1.0
    worst_t0 = t_vals[0]
    worst_t1 = t_vals[1]

    for i in range(len(t_vals) - 1):
        dt = t_vals[i + 1] - t_vals[i]
        e_in_i = 0.5 * (p_in_vals[i] + p_in_vals[i + 1]) * dt
        e_out_i = 0.5 * (q_out_vals[i] + q_out_vals[i + 1]) * dt
        abs_e_in_i = 0.5 * (abs(p_in_vals[i]) + abs(p_in_vals[i + 1])) * dt
        abs_e_out_i = 0.5 * (abs(q_out_vals[i]) + abs(q_out_vals[i + 1])) * dt
        if storage_mode == "enthalpy_h":
            dh_i = h_vals[i + 1] - h_vals[i]
        else:
            dh_i = 0.5 * (dhdt_vals[i] + dhdt_vals[i + 1]) * dt

        res_i = e_in_i - e_out_i - dh_i
        p_res_i = abs(res_i) / dt

        e_in_steps.append(e_in_i)
        e_out_steps.append(e_out_i)
        abs_e_in_steps.append(abs_e_in_i)
        abs_e_out_steps.append(abs_e_out_i)
        dh_steps.append(dh_i)
        window_res_powers.append(p_res_i)

        if p_res_i > worst_window_power:
            worst_window_power = p_res_i
            worst_t0 = t_vals[i]
            worst_t1 = t_vals[i + 1]

    total_duration = t_vals[-1] - t_vals[0]
    energy_in = math.fsum(e_in_steps)
    energy_out = math.fsum(e_out_steps)
    delta_h = (h_vals[-1] - h_vals[0]) if storage_mode == "enthalpy_h" else math.fsum(dh_steps)
    energy_residual = energy_in - energy_out - delta_h
    abs_energy_residual = abs(energy_residual)
    equiv_res_power = abs_energy_residual / total_duration

    energy_scale = max(math.fsum(abs_e_in_steps), math.fsum(abs_e_out_steps), abs(delta_h))
    rel_energy_residual: Optional[float] = (
        abs_energy_residual / energy_scale if energy_scale > 0.0 else None
    )
    rms_window_power = math.sqrt(
        math.fsum(p * p for p in window_res_powers) / float(len(window_res_powers))
    )

    reasons: List[str] = []
    warnings: List[str] = []

    if abs_power_tol is not None and equiv_res_power > abs_power_tol:
        reasons.append(
            f"Equivalent residual power {equiv_res_power:.6g} W exceeds abs_power_tol={abs_power_tol:.6g} W"
        )
    if max_window_power_tol is not None and worst_window_power > max_window_power_tol:
        reasons.append(
            f"Max window residual power {worst_window_power:.6g} W exceeds "
            f"max_window_power_tol={max_window_power_tol:.6g} W"
        )

    if rel_energy_residual is not None:
        if rel_energy_residual > rel_tol:
            reasons.append(
                f"Relative integral energy residual {rel_energy_residual:.6g} exceeds rel_tol={rel_tol:.6g}"
            )
        elif rel_energy_residual > rel_warn:
            warnings.append(
                f"Relative integral energy residual {rel_energy_residual:.6g} exceeds "
                f"rel_warn={rel_warn:.6g} (within rel_tol={rel_tol:.6g})"
            )
    else:
        zero_floor = abs_power_tol if abs_power_tol is not None else 1e-12
        if equiv_res_power > zero_floor:
            reasons.append(
                f"Zero-scale equivalent residual power {equiv_res_power:.6g} W exceeds {zero_floor:.6g} W"
            )

    status = "FAIL" if reasons else ("WARN" if warnings else "PASS")

    return {
        "validator": "energy_balance_check",
        "status": status,
        "reasons": reasons,
        "warnings": warnings,
        "inputs": {
            "mode": "transient",
            "csv": str(resolved),
            "storage_mode": storage_mode,
            "rel_tol": rel_tol,
            "rel_warn": rel_warn,
            "abs_power_tol": abs_power_tol,
            "max_window_power_tol": max_window_power_tol,
        },
        "metrics": {
            "n_samples": len(t_vals),
            "n_windows": len(window_res_powers),
            "t_start_s": t_vals[0],
            "t_end_s": t_vals[-1],
            "total_duration_s": total_duration,
            "energy_in_j": energy_in,
            "energy_out_j": energy_out,
            "delta_h_j": delta_h,
            "energy_residual_j": energy_residual,
            "abs_energy_residual_j": abs_energy_residual,
            "energy_scale_j": energy_scale,
            "rel_energy_residual": rel_energy_residual,
            "rel_energy_residual_pct": (
                100.0 * rel_energy_residual if rel_energy_residual is not None else None
            ),
            "equiv_residual_power_w": equiv_res_power,
            "max_window_residual_power_w": worst_window_power,
            "rms_window_residual_power_w": rms_window_power,
            "worst_window_s": [worst_t0, worst_t1],
        },
    }


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Steady and transient thermal energy-balance validator. "
            "Exit codes: 0=PASS/WARN, 1=FAIL, 2=INCONCLUSIVE."
        )
    )
    sub = parser.add_subparsers(dest="mode", required=True)

    p_steady = sub.add_parser("steady", help="Check steady-state sum(Q_in) - sum(Q_out)")
    p_steady.add_argument("--q-in", type=float, nargs="+", default=None, help="Incoming heat flows (W)")
    p_steady.add_argument("--q-out", type=float, nargs="+", default=None, help="Outgoing heat flows (W)")
    p_steady.add_argument("--fluxes", type=float, nargs="+", default=None, help="Signed boundary fluxes (W, +in/-out)")
    p_steady.add_argument("--rel-tol", type=float, default=1e-3, help="Relative imbalance FAIL threshold (default: 1e-3)")
    p_steady.add_argument("--rel-warn", type=float, default=1e-4, help="Relative imbalance WARN threshold (default: 1e-4)")
    p_steady.add_argument("--abs-tol", type=float, default=None, help="Optional hard absolute imbalance ceiling (W)")
    p_steady.add_argument("--abs-warn", type=float, default=None, help="Optional absolute imbalance WARN threshold (W)")

    p_trans = sub.add_parser("transient", help="Check transient CSV P_in - Q_out - dH/dt")
    p_trans.add_argument("--csv", required=True, help="Path to transient balance CSV")
    p_trans.add_argument("--base-dir", default=None, help="Optional directory containment boundary for --csv")
    p_trans.add_argument("--t-col", default="t", help="Time column name (default: t)")
    p_trans.add_argument("--p-in-col", default="p_in", help="Input power column name (default: p_in)")
    p_trans.add_argument("--q-out-col", default="q_out", help="Output heat flow column name (default: q_out)")
    p_trans.add_argument("--h-col", default="h", help="Cumulative enthalpy column name (default: h)")
    p_trans.add_argument("--dhdt-col", default="dh_dt", help="Enthalpy rate column name (default: dh_dt)")
    p_trans.add_argument("--rel-tol", type=float, default=1e-3, help="Relative integral energy FAIL threshold (default: 1e-3)")
    p_trans.add_argument("--rel-warn", type=float, default=1e-4, help="Relative integral energy WARN threshold (default: 1e-4)")
    p_trans.add_argument("--abs-power-tol", type=float, default=None, help="Optional ceiling on equivalent residual power |E_res|/T (W)")
    p_trans.add_argument("--max-window-power-tol", type=float, default=None, help="Optional ceiling on worst single-step residual power (W)")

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
        if args.mode == "steady":
            report = evaluate_steady(
                q_in=args.q_in,
                q_out=args.q_out,
                fluxes=args.fluxes,
                rel_tol=args.rel_tol,
                rel_warn=args.rel_warn,
                abs_tol=args.abs_tol,
                abs_warn=args.abs_warn,
            )
        else:
            report = evaluate_transient_csv(
                args.csv,
                base_dir=args.base_dir,
                t_col=args.t_col,
                p_in_col=args.p_in_col,
                q_out_col=args.q_out_col,
                h_col=args.h_col,
                dhdt_col=args.dhdt_col,
                rel_tol=args.rel_tol,
                rel_warn=args.rel_warn,
                abs_power_tol=args.abs_power_tol,
                max_window_power_tol=args.max_window_power_tol,
            )
    except ValueError as exc:
        report = {
            "validator": "energy_balance_check",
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
