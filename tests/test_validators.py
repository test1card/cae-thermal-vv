#!/usr/bin/env python3
"""Comprehensive stdlib unit tests for cae-thermal-vv deterministic validators."""

from __future__ import annotations

import contextlib
import io
import json
import math
import pathlib
import sys
import tempfile
import unittest

SCRIPTS_DIR = pathlib.Path(__file__).resolve().parent.parent / "scripts"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

import energy_balance_check  # noqa: E402
import fourier_units_check  # noqa: E402
import gci_check  # noqa: E402


def _run_cli(module, argv):
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        code = module.main(argv)
    payload = json.loads(buf.getvalue())
    return code, payload


class TestGciCheck(unittest.TestCase):
    def test_normal_pass_with_formal_order(self):
        # f(h) = 4.2 + 0.01 * h^2.0 on h = [1.0, 1.5, 2.25] (r = 1.5)
        h = [1.0, 1.5, 2.25]
        f = [4.2 + 0.01 * (hi ** 2.0) for hi in h]
        code, rep = _run_cli(
            gci_check,
            ["--h", "1.0", "1.5", "2.25", "--f", *(str(v) for v in f), "--formal-order", "2.0", "--max-gci-pct", "1.0"],
        )
        self.assertEqual(code, 0)
        self.assertEqual(rep["status"], "PASS")
        pt = rep["metrics"]["primary_triplet"]
        self.assertAlmostEqual(pt["p_obs"], 2.0, places=10)
        self.assertAlmostEqual(pt["f_ext21"], 4.2, places=10)
        self.assertTrue(rep["metrics"]["formal_order_confirmed"])
        self.assertTrue(rep["metrics"]["asymptotic_confirmed"])

    def test_unequal_r_celik_exact_recovery(self):
        # Non-equal refinement ratios r21 = 1.35, r32 = 1.75; exact order p = 2.35
        h1 = 0.002
        h2 = h1 * 1.35
        h3 = h2 * 1.75
        f_exact = 12.3456
        c = 500.0
        p_true = 2.35
        f = [f_exact + c * (hi ** p_true) for hi in (h1, h2, h3)]

        rep = gci_check.evaluate_gci([h1, h2, h3], f, formal_order=2.35)
        self.assertEqual(rep["status"], "PASS")
        pt = rep["metrics"]["primary_triplet"]
        self.assertFalse(pt["equal_r"])
        self.assertAlmostEqual(pt["p_obs"], p_true, places=10)
        self.assertAlmostEqual(pt["f_ext21"], f_exact, places=10)
        expected_gci_abs = 1.25 * abs(f[1] - f[0]) / math.expm1(p_true * math.log(1.35))
        self.assertAlmostEqual(pt["gci_fine_abs"], expected_gci_abs, places=12)

    def test_equal_r_ar_degeneracy_warning(self):
        # Deliberately non-asymptotic p = 0.4 on equal r = 1.5 without --formal-order:
        # AR still algebraically equals |f1/f2| ~ 0.999, proving AR tautology!
        h = [1.0, 1.5, 2.25]
        f = [100.0 + 0.1 * (hi ** 0.4) for hi in h]
        code, rep = _run_cli(
            gci_check,
            ["--h", "1.0", "1.5", "2.25", "--f", *(str(v) for v in f)],
        )
        self.assertEqual(code, 0)
        self.assertEqual(rep["status"], "WARN")
        pt = rep["metrics"]["primary_triplet"]
        self.assertAlmostEqual(pt["p_obs"], 0.4, places=10)
        self.assertTrue(pt["ar_matches_f1_over_f2"])
        self.assertAlmostEqual(pt["ar_observed"], abs(f[0] / f[1]), places=10)
        self.assertFalse(rep["metrics"]["asymptotic_confirmed"])
        self.assertTrue(any("degenerates to |f1/f2|" in w for w in rep["warnings"]))

    def test_four_grid_confirms_asymptotic_without_formal_order(self):
        h = [1.0, 1.4, 2.1, 3.15]
        f = [5.0 + 0.02 * (hi ** 1.8) for hi in h]
        rep = gci_check.evaluate_gci(h, f)
        self.assertEqual(rep["status"], "PASS")
        self.assertTrue(rep["metrics"]["four_grid_asymptotic_confirmed"])
        self.assertAlmostEqual(rep["metrics"]["asymptotic_order_drift_rel"], 0.0, places=9)

    def test_strict_asymptotic_fails_when_coarse_four_grid_triplet_fails(self):
        # P2-6b regression: fine triplet passes (p=2), coarse triplet (2,4,8) is oscillatory ->
        # four_grid_asymptotic_confirmed=False; --strict-asymptotic MUST promote to FAIL (exit 1).
        argv_base = [
            "--h", "1", "2", "4", "8",
            "--f", "100.01", "100.04", "100.16", "99",
            "--formal-order", "2",
        ]
        code_warn, rep_warn = _run_cli(gci_check, argv_base)
        self.assertEqual(code_warn, 0)
        self.assertEqual(rep_warn["status"], "WARN")
        self.assertFalse(rep_warn["metrics"]["four_grid_asymptotic_confirmed"])

        code_strict, rep_strict = _run_cli(gci_check, [*argv_base, "--strict-asymptotic"])
        self.assertEqual(code_strict, 1)
        self.assertEqual(rep_strict["status"], "FAIL")
        self.assertFalse(rep_strict["metrics"]["four_grid_asymptotic_confirmed"])
        self.assertTrue(any("Coarser triplet" in r for r in rep_strict["reasons"]))

    def test_strict_asymptotic_fails_uncorroborated_three_grid(self):
        h = [1.0, 1.5, 2.25]
        f = [10.0 + (hi ** 2.0) for hi in h]
        code, rep = _run_cli(
            gci_check,
            ["--h", "1.0", "1.5", "2.25", "--f", *(str(v) for v in f), "--strict-asymptotic"],
        )
        self.assertEqual(code, 1)
        self.assertEqual(rep["status"], "FAIL")
        self.assertFalse(rep["metrics"]["asymptotic_confirmed"])

    def test_unequal_r_sqrt_h_exact_p_half(self):
        # phi = 10 + sqrt(h) on h = [1, 2, 3]: R = 1.303225 < R_crit = ln(2)/ln(1.5) = 1.709511 -> p = 0.5
        h = [1.0, 2.0, 3.0]
        f = [10.0 + math.sqrt(hi) for hi in h]
        code, rep = _run_cli(
            gci_check,
            ["--h", "1", "2", "3", "--f", *(repr(v) for v in f), "--formal-order", "0.5", "--strict-asymptotic"],
        )
        self.assertEqual(code, 0)
        self.assertEqual(rep["status"], "PASS")
        pt = rep["metrics"]["primary_triplet"]
        self.assertAlmostEqual(pt["p_obs"], 0.5, places=10)
        self.assertAlmostEqual(pt["f_ext21"], 10.0, places=10)

    def test_oscillatory_r_fails(self):
        # eps21 = +0.05, eps32 = -0.10 -> R = -0.5 < 0
        code, rep = _run_cli(
            gci_check,
            ["--h", "1.0", "1.5", "2.25", "--f", "10.00", "10.05", "9.95"],
        )
        self.assertEqual(code, 1)
        self.assertEqual(rep["status"], "FAIL")
        self.assertEqual(rep["metrics"]["primary_triplet"]["regime"], "oscillatory")

    def test_divergent_r_fails(self):
        # eps21 = 0.20, eps32 = 0.10 -> R = 2.0 >= 1.0
        code, rep = _run_cli(
            gci_check,
            ["--h", "1.0", "1.5", "2.25", "--f", "10.00", "10.20", "10.30"],
        )
        self.assertEqual(code, 1)
        self.assertEqual(rep["status"], "FAIL")
        self.assertEqual(rep["metrics"]["primary_triplet"]["regime"], "divergent")

    def test_unequal_r_divergent_above_rcrit_fails(self):
        # r21 = 2.0, r32 = 1.4 -> R_crit = ln(2)/ln(1.4) ~ 2.060
        # Choose R = 2.2 > R_crit (even though monotonic signs) -> divergent
        code, rep = _run_cli(
            gci_check,
            ["--h", "1.0", "2.0", "2.8", "--f", "10.0", "10.22", "10.32"],
        )
        self.assertEqual(code, 1)
        self.assertEqual(rep["status"], "FAIL")
        self.assertEqual(rep["metrics"]["primary_triplet"]["regime"], "divergent")

    def test_refinement_ratio_below_1_3_fails(self):
        h = [1.0, 1.2, 1.44]
        f = [4.0 + 0.01 * (hi ** 2) for hi in h]
        code, rep = _run_cli(
            gci_check,
            ["--h", "1.0", "1.2", "1.44", "--f", *(str(v) for v in f), "--formal-order", "2.0"],
        )
        self.assertEqual(code, 1)
        self.assertEqual(rep["status"], "FAIL")
        self.assertTrue(any("< min_r" in r for r in rep["reasons"]))

    def test_max_gci_pct_exceeded_fails(self):
        h = [1.0, 1.5, 2.25]
        f = [1.0 + 0.2 * (hi ** 2) for hi in h]
        code, rep = _run_cli(
            gci_check,
            ["--h", "1.0", "1.5", "2.25", "--f", *(str(v) for v in f), "--formal-order", "2.0", "--max-gci-pct", "1.0"],
        )
        self.assertEqual(code, 1)
        self.assertEqual(rep["status"], "FAIL")
        self.assertTrue(any("exceeds --max-gci-pct" in r for r in rep["reasons"]))

    def test_zero_signal_is_inconclusive(self):
        code, rep = _run_cli(
            gci_check,
            ["--h", "1.0", "1.5", "2.25", "--f", "4.2", "4.2", "4.2"],
        )
        self.assertEqual(code, 2)
        self.assertEqual(rep["status"], "INCONCLUSIVE")

    def test_cells_option_works(self):
        # 3D: N = [64000, 16000, 4000] -> h ratios = 4^(1/3) ~ 1.5874 >= 1.3
        cells = [64000, 16000, 4000]
        hs = [n ** (-1.0 / 3.0) for n in cells]
        f = [10.0 + 10.0 * (hi ** 2.0) for hi in hs]
        code, rep = _run_cli(
            gci_check,
            ["--cells", "64000", "16000", "4000", "--dim", "3", "--f", *(str(v) for v in f), "--formal-order", "2.0"],
        )
        self.assertEqual(code, 0)
        self.assertEqual(rep["status"], "PASS")
        self.assertAlmostEqual(rep["metrics"]["primary_triplet"]["p_obs"], 2.0, places=9)

    def test_nan_and_inf_rejected(self):
        for bad in ("nan", "inf", "-inf"):
            code, rep = _run_cli(gci_check, ["--h", "1.0", "1.5", "2.25", "--f", "1.0", bad, "2.0"])
            self.assertEqual(code, 1)
            self.assertEqual(rep["status"], "FAIL")
            self.assertTrue(any("finite" in r for r in rep["reasons"]))


class TestEnergyBalanceCheck(unittest.TestCase):
    def test_steady_pass_and_cryo_abs_tol(self):
        code, rep = _run_cli(
            energy_balance_check,
            ["steady", "--q-in", "0.005", "--q-out", "0.0049996", "--abs-tol", "1e-6"],
        )
        self.assertEqual(code, 0)
        self.assertEqual(rep["status"], "PASS")
        self.assertAlmostEqual(rep["metrics"]["abs_imbalance_w"], 4e-7, places=12)

    def test_steady_signed_fluxes_pass(self):
        code, rep = _run_cli(
            energy_balance_check,
            ["steady", "--fluxes", "1.5", "0.5", "-1.99995"],
        )
        self.assertEqual(code, 0)
        self.assertEqual(rep["status"], "PASS")

    def test_steady_warn_and_fail(self):
        code_w, rep_w = _run_cli(
            energy_balance_check,
            ["steady", "--q-in", "10.0", "--q-out", "9.995"],
        )
        self.assertEqual(code_w, 0)
        self.assertEqual(rep_w["status"], "WARN")

        code_f, rep_f = _run_cli(
            energy_balance_check,
            ["steady", "--q-in", "0.005", "--q-out", "0.004998", "--abs-tol", "1e-6"],
        )
        self.assertEqual(code_f, 1)
        self.assertEqual(rep_f["status"], "FAIL")

    def test_steady_nan_inf_rejected(self):
        for bad in ("nan", "inf", "-inf"):
            code, rep = _run_cli(energy_balance_check, ["steady", "--q-in", bad, "--q-out", "1.0"])
            self.assertEqual(code, 1)
            self.assertEqual(rep["status"], "FAIL")

    def test_transient_csv_enthalpy_pass_and_fail(self):
        with tempfile.TemporaryDirectory() as td:
            good_csv = pathlib.Path(td) / "good.csv"
            # P_in = 0.010 W, Q_out = 0.004 W -> net = 0.006 W -> H(t) = 0.006 * t
            good_csv.write_text(
                "t,p_in,q_out,h\n"
                "0.0,0.010,0.004,0.000\n"
                "1.0,0.010,0.004,0.006\n"
                "2.0,0.010,0.004,0.012\n"
                "3.0,0.010,0.004,0.018\n",
                encoding="utf-8",
            )
            code, rep = _run_cli(
                energy_balance_check,
                ["transient", "--csv", str(good_csv), "--base-dir", td, "--abs-power-tol", "1e-6"],
            )
            self.assertEqual(code, 0)
            self.assertEqual(rep["status"], "PASS")
            self.assertAlmostEqual(rep["metrics"]["equiv_residual_power_w"], 0.0, places=12)

            bad_csv = pathlib.Path(td) / "bad.csv"
            # Drift of 0.0005 J over 2 s -> 2.5e-4 W > 1e-6 W ceiling
            bad_csv.write_text(
                "t,p_in,q_out,h\n"
                "0.0,0.010,0.004,0.0000\n"
                "1.0,0.010,0.004,0.00575\n"
                "2.0,0.010,0.004,0.01150\n",
                encoding="utf-8",
            )
            code_f, rep_f = _run_cli(
                energy_balance_check,
                ["transient", "--csv", str(bad_csv), "--abs-power-tol", "1e-6"],
            )
            self.assertEqual(code_f, 1)
            self.assertEqual(rep_f["status"], "FAIL")

    def test_transient_csv_dh_dt_mode(self):
        with tempfile.TemporaryDirectory() as td:
            rate_csv = pathlib.Path(td) / "rate.csv"
            rate_csv.write_text(
                "t,p_in,q_out,dh_dt\n"
                "0.0,0.020,0.005,0.015\n"
                "1.0,0.020,0.010,0.010\n"
                "2.0,0.020,0.015,0.005\n",
                encoding="utf-8",
            )
            code, rep = _run_cli(energy_balance_check, ["transient", "--csv", str(rate_csv)])
            self.assertEqual(code, 0)
            self.assertEqual(rep["status"], "PASS")
            self.assertEqual(rep["inputs"]["storage_mode"], "rate_dh_dt")

    def test_transient_rejects_nan_empty_nonmonotonic_and_traversal(self):
        with tempfile.TemporaryDirectory() as td:
            nan_csv = pathlib.Path(td) / "nan.csv"
            nan_csv.write_text("t,p_in,q_out,h\n0.0,1.0,1.0,0.0\n1.0,nan,1.0,0.0\n", encoding="utf-8")
            code, rep = _run_cli(energy_balance_check, ["transient", "--csv", str(nan_csv)])
            self.assertEqual(code, 1)
            self.assertEqual(rep["status"], "FAIL")

            empty_csv = pathlib.Path(td) / "empty.csv"
            empty_csv.write_text("", encoding="utf-8")
            code_e, rep_e = _run_cli(energy_balance_check, ["transient", "--csv", str(empty_csv)])
            self.assertEqual(code_e, 1)
            self.assertEqual(rep_e["status"], "FAIL")

            bad_t_csv = pathlib.Path(td) / "bad_t.csv"
            bad_t_csv.write_text("t,p_in,q_out,h\n0.0,1.0,1.0,0.0\n0.0,1.0,1.0,0.0\n", encoding="utf-8")
            code_t, rep_t = _run_cli(energy_balance_check, ["transient", "--csv", str(bad_t_csv)])
            self.assertEqual(code_t, 1)
            self.assertEqual(rep_t["status"], "FAIL")

            # Path traversal explicitly blocked
            traversal_path = str(pathlib.Path(td) / ".." / pathlib.Path(td).name / "nan.csv")
            code_tr, rep_tr = _run_cli(energy_balance_check, ["transient", "--csv", traversal_path])
            self.assertEqual(code_tr, 1)
            self.assertEqual(rep_tr["status"], "FAIL")
            self.assertTrue(any("Path traversal" in r for r in rep_tr["reasons"]))


class TestFourierUnitsCheck(unittest.TestCase):
    def test_si_vs_mm_tonne_s_equivalence_at_4k_copper(self):
        # 4 K OFHC Cu (RRR~100): k = 600 W/(m*K), rho = 8960 kg/m^3, cp = 0.09 J/(kg*K)
        # alpha = 600 / (8960 * 0.09) = 0.7440476 m^2/s
        # Choose L = 0.1 m (100 mm), dx = 0.005 m (5 mm), dt = 5e-4 s -> Fo_dx = 14.88, Fo_L = 0.0372
        code_si, rep_si = _run_cli(
            fourier_units_check,
            [
                "--unit-system", "si",
                "--k", "600",
                "--rho", "8960",
                "--cp", "0.09",
                "--dt", "5e-4",
                "--dx", "0.005",
                "--length", "0.1",
                "--h-conv", "500",
                "--mass", "0.896",
                "--volume", "1e-4",
            ],
        )
        self.assertEqual(code_si, 0)
        self.assertEqual(rep_si["status"], "PASS")

        # Exact mm-tonne-s conversion:
        # k = 600 mW/(mm*K), rho = 8.96e-9 tonne/mm^3, cp = 9e4 mJ/(tonne*K)
        # L = 100 mm, dx = 5 mm, h = 0.5 mW/(mm^2*K), V = 1e5 mm^3, mass = 8.96e-4 tonne
        code_mm, rep_mm = _run_cli(
            fourier_units_check,
            [
                "--unit-system", "mm-tonne-s",
                "--k", "600",
                "--rho", "8.96e-9",
                "--cp", "9e4",
                "--dt", "5e-4",
                "--dx", "5.0",
                "--length", "100.0",
                "--h-conv", "0.5",
                "--mass", "8.96e-4",
                "--volume", "1e5",
            ],
        )
        self.assertEqual(code_mm, 0)
        self.assertEqual(rep_mm["status"], "PASS")

        self.assertAlmostEqual(
            rep_si["metrics"]["alpha_m2_per_s"],
            rep_mm["metrics"]["alpha_m2_per_s"],
            places=10,
        )
        self.assertAlmostEqual(
            rep_si["metrics"]["fourier_elem"]["Fo_dx"],
            rep_mm["metrics"]["fourier_elem"]["Fo_dx"],
            places=10,
        )
        self.assertAlmostEqual(
            rep_si["metrics"]["fourier_domain"]["Fo_L"],
            rep_mm["metrics"]["fourier_domain"]["Fo_L"],
            places=10,
        )
        self.assertAlmostEqual(
            rep_si["metrics"]["biot"]["Bi"],
            rep_mm["metrics"]["biot"]["Bi"],
            places=10,
        )
        self.assertEqual(rep_si["metrics"]["biot"]["regime"], "thermally_thin")

    def test_unit_mismatch_caught(self):
        # SI rho entered in mm-tonne-s -> FAIL
        code1, rep1 = _run_cli(
            fourier_units_check,
            ["--unit-system", "mm-tonne-s", "--k", "400", "--rho", "8960", "--cp", "3.85e8"],
        )
        self.assertEqual(code1, 1)
        self.assertEqual(rep1["status"], "FAIL")

        # mm-tonne-s cp entered in SI -> FAIL
        code2, rep2 = _run_cli(
            fourier_units_check,
            ["--unit-system", "si", "--k", "400", "--rho", "8960", "--cp", "3.85e8"],
        )
        self.assertEqual(code2, 1)
        self.assertEqual(rep2["status"], "FAIL")

        # SI cp entered in mm-tonne-s -> FAIL
        code3, rep3 = _run_cli(
            fourier_units_check,
            ["--unit-system", "mm-tonne-s", "--k", "400", "--rho", "8.96e-9", "--cp", "385"],
        )
        self.assertEqual(code3, 1)
        self.assertEqual(rep3["status"], "FAIL")

    def test_cad_mass_volume_1g_check_fails_on_unit_error(self):
        code, rep = _run_cli(
            fourier_units_check,
            [
                "--unit-system", "si",
                "--k", "400",
                "--rho", "8960",
                "--cp", "385",
                "--mass", "0.896",
                "--volume", "1e5",  # mm^3 mistakenly passed as m^3
            ],
        )
        self.assertEqual(code, 1)
        self.assertEqual(rep["status"], "FAIL")
        self.assertTrue(any("Mass-volume" in r for r in rep["reasons"]))

    def test_fourier_lower_oscillation_warn_and_upper_fail(self):
        # 300 K Cu: alpha ~ 1.16e-4 m^2/s. With dx = 0.01 m, dt = 1e-3 s -> Fo_dx = 1.16e-3 < 0.10 -> WARN
        code_w, rep_w = _run_cli(
            fourier_units_check,
            ["--unit-system", "si", "--k", "400", "--rho", "8960", "--cp", "385", "--dt", "1e-3", "--dx", "0.01"],
        )
        self.assertEqual(code_w, 0)
        self.assertEqual(rep_w["status"], "WARN")
        self.assertTrue(any("oscillation" in w for w in rep_w["warnings"]))

        # Upper bound Fo_L > 1.0 -> FAIL
        code_f, rep_f = _run_cli(
            fourier_units_check,
            ["--unit-system", "si", "--k", "400", "--rho", "8960", "--cp", "385", "--dt", "100.0", "--length", "0.05"],
        )
        self.assertEqual(code_f, 1)
        self.assertEqual(rep_f["status"], "FAIL")

    def test_explicit_stability_and_biot_regimes(self):
        code_exp, rep_exp = _run_cli(
            fourier_units_check,
            [
                "--unit-system", "si",
                "--k", "400",
                "--rho", "8960",
                "--cp", "385",
                "--dt", "1.0",
                "--dx", "0.01",
                "--scheme", "explicit",
                "--dim", "3",
            ],
        )
        self.assertEqual(code_exp, 1)
        self.assertEqual(rep_exp["status"], "FAIL")

        rep_b = fourier_units_check.evaluate_fourier_units(
            unit_system="si", k=15.0, rho=7900.0, cp=500.0, length=0.1, h_conv=5000.0
        )
        self.assertEqual(rep_b["metrics"]["biot"]["regime"], "conduction_limited")

    def test_nan_inf_rejected(self):
        for bad in ("nan", "inf", "-inf"):
            code, rep = _run_cli(
                fourier_units_check,
                ["--unit-system", "si", "--k", bad, "--rho", "8960", "--cp", "385"],
            )
            self.assertEqual(code, 1)
            self.assertEqual(rep["status"], "FAIL")


if __name__ == "__main__":
    unittest.main()
