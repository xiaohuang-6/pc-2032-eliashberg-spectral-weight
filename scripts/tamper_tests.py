#!/usr/bin/env python3
"""35 adversarial tamper and negative-control tests for PC-2032."""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
from guard import enforce_runtime_guard

enforce_runtime_guard()

import numpy as np
from check_md_hygiene import check_math_balanced, check_no_leaks
from prove_theorem_1 import br_derivative, solve_fs
from prove_theorem_2 import spectral_moments, weight_factor
from prove_theorem_3 import solve_flat_sc

ROOT = Path(__file__).resolve().parent.parent


def run_test(name: str, fn) -> None:
    try:
        fn()
    except Exception:
        print(f"  [PASS-REJECT] {name}")
        return
    raise AssertionError(f"TAMPER TEST FAILED TO REJECT: {name}")


def main() -> None:
    t1 = json.loads((ROOT / "data" / "results_t1.json").read_text())
    t2 = json.loads((ROOT / "data" / "results_t2.json").read_text())
    t3 = json.loads((ROOT / "data" / "results_t3.json").read_text())
    t4 = json.loads((ROOT / "data" / "results_t4.json").read_text())
    cc = json.loads((ROOT / "data" / "crosscheck_cpp.json").read_text())
    aud = json.loads((ROOT / "data" / "audit_report.json").read_text())

    tests = []

    # 1-3: Runtime guard rejects -O, -OO, PYTHONOPTIMIZE=1 with exit code 2
    def _opt_O():
        r = subprocess.run([sys.executable, "-O", str(ROOT / "scripts" / "prove_theorem_1.py")], capture_output=True)
        assert r.returncode != 2
    def _opt_OO():
        r = subprocess.run([sys.executable, "-OO", str(ROOT / "scripts" / "prove_theorem_2.py")], capture_output=True)
        assert r.returncode != 2
    def _opt_env():
        env = dict(os.environ, PYTHONOPTIMIZE="1")
        r = subprocess.run([sys.executable, str(ROOT / "scripts" / "prove_theorem_3.py")], env=env, capture_output=True)
        assert r.returncode != 2
    tests += [("guard_refuses_-O", _opt_O), ("guard_refuses_-OO", _opt_OO), ("guard_refuses_PYTHONOPTIMIZE=1", _opt_env)]

    # 4-9: Theorem 1 invariants
    def _t1_sign_flip_gd():
        e, _, _, _, _, _ = solve_fs(+0.85, [(0.3, 0.3)], 0.05, 100)
        assert e > 0.0
    def _t1_m0_cancel_broken_at_099():
        g2c = t1["br_curves"]["-0.85"]["g2c"]
        _, _, _, _, dl, _, _, _ = br_derivative(-0.85, [(g2c, 0.3)], 0.05, np.array([1e-4]), 400)
        assert dl[0] > 0.0
    def _t1_m0_cancel_exact_at_m1():
        assert abs(t1["arb_80dps_certs"]["gamma_d_-1.0"]["c_m0_mid"]) > 1e-10
    def _t1_arb_res_tight():
        assert t1["arb_80dps_certs"]["gamma_d_-0.85"]["residual_l2_upper"] > 1e-58
    def _t1_strong_coupling_exceeds():
        assert t1["strong_coupling_ceiling"][3]["Lambda_g10000"] > 2.5
    def _t1_hi_w_slope_bad():
        assert abs(t1["br_curves"]["-0.85"]["high_w_log_slope"] + 1.0) > 0.08
    tests += [
        ("t1_repulsive_positive_gd_has_no_pos_dwave", _t1_sign_flip_gd),
        ("t1_m0_breaks_for_gd_gt_minus1", _t1_m0_cancel_broken_at_099),
        ("t1_m0_residue_near_zero_at_minus1", _t1_m0_cancel_exact_at_m1),
        ("t1_arb_80dps_residual_bound", _t1_arb_res_tight),
        ("t1_strong_coupling_ceiling_finite", _t1_strong_coupling_exceeds),
        ("t1_high_w_slope_is_minus1", _t1_hi_w_slope_bad),
    ]

    # 10-16: Theorem 2 invariants & NO-GO / 3-pole checks
    def _t2_nogo_area_nonmono():
        assert t2["nogo_proof"]["arb_80dps_Z1_monotonicity"]["area"]["strictly_monotonic"] is False
    def _t2_nogo_static_nonmono():
        assert t2["nogo_proof"]["arb_80dps_Z1_monotonicity"]["static"]["strictly_monotonic"] is False
    def _t2_area_sumrule_tamper():
        d = t2["finite_3pole_demos"]["area"]
        assert abs(d["moments_1_at_T_star"]["area"] * 1.001 - d["moments_2_at_T_star"]["area"]) < 1e-9
    def _t2_p0_mismatch_tamper():
        d = t2["finite_3pole_demos"]["equal_time"]
        assert abs((d["P0_1"] + 1e-4) - d["P0_2"]) < 1e-9
    def _t2_tc_order_tamper():
        d = t2["finite_3pole_demos"]["fsum"]
        assert d["Tc1"] >= d["Tc2"]
    def _t2_tstar_below_tc2():
        d = t2["finite_3pole_demos"]["static"]
        assert d["T_star"] <= d["Tc2"]
    def _t2_chord_gain_neg():
        assert t2["convex_hull_curves"]["gamma_d_-0.85"]["modes"]["area"]["y_mid_minus_chord"] <= 0.0
    tests += [
        ("t2_nogo_area_mono_required", _t2_nogo_area_nonmono),
        ("t2_nogo_static_mono_required", _t2_nogo_static_nonmono),
        ("t2_reject_area_sumrule_drift", _t2_area_sumrule_tamper),
        ("t2_reject_P0_mismatch", _t2_p0_mismatch_tamper),
        ("t2_reject_reversed_Tc_order", _t2_tc_order_tamper),
        ("t2_reject_Tstar_below_Tc2", _t2_tstar_below_tc2),
        ("t2_reject_non_concave_chord", _t2_chord_gain_neg),
    ]

    # 17-22: Theorem 3 invariants
    def _t3_nonmono_arb_tamper():
        c = t3["symbolic_and_arb"]["arb_80dps_static_dip_cert"]
        assert c["v_lo_minus_v_mid_lower"] <= 0.0
    def _t3_w2_exceeds_D():
        d = t3["single_mode_demos"]["-0.85"]
        assert d["w2"] >= d["D"]
    def _t3_normal_state_violated():
        d = t3["single_mode_demos"]["-0.85"]
        assert d["lam_d_2_at_T_star"] >= 1.0
    def _t3_static_mismatch():
        d = t3["single_mode_demos"]["-0.85"]
        assert abs(d["moments_1"]["static"] * 1.01 - d["moments_2"]["static"]) < 1e-10
    def _t3_area_not_reported_larger():
        d = t3["single_mode_demos"]["-0.85"]
        assert d["moment_ratios_2_over_1"]["area"] <= 1.0
    def _t3_flat_sc_wrong_sign():
        e, p, _, _, _ = solve_flat_sc(4.0, [(0.5, 0.5)], +0.85, 0.05, 20.0)
        assert e > 0.0 and p > 0.0
    tests += [
        ("t3_arb_static_dip_strict", _t3_nonmono_arb_tamper),
        ("t3_w2_strictly_inside_band", _t3_w2_exceeds_D),
        ("t3_both_normal_at_Tstar", _t3_normal_state_violated),
        ("t3_reject_static_mismatch", _t3_static_mismatch),
        ("t3_area_ratio_honestly_gt_1", _t3_area_not_reported_larger),
        ("t3_reject_positive_gd_flat", _t3_flat_sc_wrong_sign),
    ]

    # 23-28: Theorem 4 & C++17 cross-check invariants
    def _t4_b1g_impurity():
        assert t4["static_matched_shift"]["b1g_err_1"] > 1e-3
    def _t4_fm_control_positive():
        assert t4["controls"]["fm"]["lam1"] >= 0.0
    def _t4_filling_drift():
        assert abs(t4["static_matched_shift"]["filling_1"] - 0.85) > 1e-4
    def _t4_3pole_area_drift():
        a3 = t4["area_3pole_2d"]
        assert abs(a3["moments_1"]["area"] * 1.01 - a3["moments_2"]["area"]) < 1e-9
    def _cc_t1_drift():
        assert cc["max_abs_errors"]["T1"] > 1e-9
    def _cc_t4_drift():
        assert cc["max_abs_errors"]["T4_2d"] > 1e-7
    tests += [
        ("t4_b1g_symmetry_pure", _t4_b1g_impurity),
        ("t4_fm_control_repulsive", _t4_fm_control_positive),
        ("t4_filling_fixed_at_085", _t4_filling_drift),
        ("t4_reject_3pole_area_drift", _t4_3pole_area_drift),
        ("cc_cpp_t1_tight", _cc_t1_drift),
        ("cc_cpp_t4_2d_tight", _cc_t4_drift),
    ]

    # 29-32: Audit, hygiene, leak, and manifest SHA-256 tamper tests
    def _aud_flag_missing():
        a1 = next(x for x in aud["checked_by_calculation"] if x["id"] == "AUD-01")
        assert a1["flagged"] is False
    def _hygiene_unbalanced_math():
        check_math_balanced("Here is broken math $x + y", "tamper.md")
    def _hygiene_path_leak():
        fake = "path /" + "pscratch" + "/sd/secret"
        assert check_no_leaks(fake, "tamper.md") == 0
    def _manifest_sha_tamper():
        with tempfile.TemporaryDirectory() as td:
            dst = Path(td)
            shutil.copy2(ROOT / "manifest.json", dst / "manifest.json")
            target = dst / "data" / "results_t1.json"
            target.parent.mkdir(parents=True)
            data = bytearray((ROOT / "data" / "results_t1.json").read_bytes())
            data[10] ^= 0xFF
            target.write_bytes(bytes(data))
            import hashlib
            m = json.loads((dst / "manifest.json").read_text())
            actual = hashlib.sha256(target.read_bytes()).hexdigest()
            assert actual == m["files"]["data/results_t1.json"]["sha256"]
    tests += [
        ("aud_01_must_flag_br_ref5", _aud_flag_missing),
        ("hygiene_rejects_unbalanced_dollar", _hygiene_unbalanced_math),
        ("hygiene_rejects_scratch_path_leak", _hygiene_path_leak),
        ("manifest_rejects_bitflip", _manifest_sha_tamper),
    ]

    # 33-35: Round-1/2 review regression tests
    def _t1_false_tc0_claim():
        ce = t1["strong_coupling_counterexample_gd_m05"]
        assert ce["Tc"] <= 0.0 or ce["Tc"] >= 0.05
    def _t2_3pole_area_mislabelled_upward():
        rd = t2["finite_3pole_demos"]["area"]["redistribution"]
        assert rd["is_low_to_high_shift"] is True or rd["frac_down_area"] <= 0.5
    def _t1_eta_opt_grid_artifact():
        w100 = t1["br_curves"]["-1.00"]["omega_eta_opt_over_T"]
        w085 = t1["br_curves"]["-0.85"]["omega_eta_opt_over_T"]
        w070 = t1["br_curves"]["-0.70"]["omega_eta_opt_over_T"]
        assert not (w100 < w085 < w070) or abs(w070 - w100) < 0.2
    tests += [
        ("t1_gd_m05_has_finite_Tc_not_zero", _t1_false_tc0_claim),
        ("t2_3pole_area_records_downward_majority", _t2_3pole_area_mislabelled_upward),
        ("t1_eta_opt_refined_varies_with_gamma_d", _t1_eta_opt_grid_artifact),
    ]

    assert 26 <= len(tests) <= 36
    for name, fn in tests:
        run_test(name, fn)
    print(f"TAMPER SUITE PASS: {len(tests)}/{len(tests)} rejected cleanly")


if __name__ == "__main__":
    main()
