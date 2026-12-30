#!/usr/bin/env python3
"""Theorem 4 & C++17 Cross-Check: Runs the zero-dependency ISO C++17 solver
on the full 2D square-lattice linearized Eliashberg model and independently
cross-checks Theorems 1, 2, 3, and 2D Nk=16/N=24 against Python/NumPy."""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
from guard import enforce_runtime_guard

enforce_runtime_guard()

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
BIN = ROOT / "build" / "eliashberg_2d"


def python_2d_crosscheck(nk: int = 16, n_pos: int = 24, T: float = 0.05,
                         g2: float = 0.25, wb: float = 0.30, tp: float = -0.3,
                         target_n: float = 0.85, xi_corr: float = 2.0) -> dict:
    """Independent Python/NumPy 2D square-lattice Eliashberg solver for cross-check."""
    from scipy.optimize import brentq

    k = np.linspace(0.0, 2.0 * np.pi, nk, endpoint=False)
    kx, ky = np.meshgrid(k, k, indexing="ij")
    eps_k = -2.0 * (np.cos(kx) + np.cos(ky)) - 4.0 * tp * np.cos(kx) * np.cos(ky)
    dk = np.cos(kx) - np.cos(ky)
    fq = 1.0 / (1.0 + (xi_corr**2) * (2.0 + np.cos(kx) + np.cos(ky)))
    fq /= np.mean(fq)

    nf = 2 * n_pos
    ns_f = np.arange(-n_pos, n_pos)
    wn = (2 * ns_f + 1) * np.pi * T
    # Exact non-periodic matrix D(n - n')
    nu_diff = 2.0 * np.pi * T * (ns_f[:, None] - ns_f[None, :])
    D_mat = g2 * 2.0 * wb / (nu_diff**2 + wb**2)
    fq_fft = np.fft.fft2(fq)

    def apply_V(X: np.ndarray) -> np.ndarray:
        # X shape (nf, nk, nk)
        conv_k = np.fft.ifft2(fq_fft[None, :, :] * np.fft.fft2(X, axes=(1, 2)), axes=(1, 2)) / (nk * nk)
        return np.einsum("ij,jkl->ikl", D_mat, conv_k)

    def filling(mu: float, sig: np.ndarray) -> float:
        xi = eps_k - mu
        n_bare = 2.0 * np.mean(1.0 / (np.exp(np.clip(xi / T, -60.0, 60.0)) + 1.0))
        G = 1.0 / (1j * wn[:, None, None] - xi[None, :, :] - sig)
        G0 = 1.0 / (1j * wn[:, None, None] - xi[None, :, :])
        n_diff = 2.0 * T * np.sum(np.real(G - G0)) / (nk * nk)
        return float(n_bare + n_diff)

    sig = np.zeros((nf, nk, nk), dtype=np.complex128)
    mu = float(brentq(lambda m: filling(m, sig) - target_n, -3.0, 2.0, xtol=1e-12))
    for it in range(1, 121):
        xi = eps_k - mu
        G = 1.0 / (1j * wn[:, None, None] - xi[None, :, :] - sig)
        sn = T * apply_V(G)
        err = float(np.max(np.abs(sn - sig)))
        val = float(np.max(np.abs(sn)))
        mix = 0.5 if it < 5 else 0.45
        sig = (1.0 - mix) * sig + mix * sn
        mu_new = float(brentq(lambda m: filling(m, sig) - target_n, mu - 1.5, mu + 1.5, xtol=1e-12))
        if err < 1e-10 * (1.0 + val) and abs(mu_new - mu) < 1e-10:
            mu = mu_new
            break
        mu = mu_new
    xi = eps_k - mu
    G = 1.0 / (1j * wn[:, None, None] - xi[None, :, :] - sig)
    absG = np.abs(G)
    ag2 = absG**2
    ag02 = 1.0 / (wn[:, None, None] ** 2 + xi[None, :, :] ** 2)
    P0_raw = float(T * np.sum((dk[None, :, :] ** 2) * ag2) / (nk * nk))
    b_exact = np.where(np.abs(xi) < 1e-10, 1.0 / (4.0 * T), np.tanh(xi / (2.0 * T)) / (2.0 * xi))
    P0_tail = float((np.sum((dk**2) * b_exact) + T * np.sum((dk[None, :, :] ** 2) * (ag2 - ag02))) / (nk * nk))

    # B1g power iteration
    phi = dk[None, :, :] / np.sqrt(wn[:, None, None] ** 2 + 1.0)
    phi /= np.linalg.norm(phi)
    eig = 0.0
    for _ in range(160):
        nphi = -T * absG * np.real(apply_V(absG * phi))
        # B1g + even-w symmetrize
        nphi = 0.5 * (nphi + nphi[::-1])
        mx = (-np.arange(nk)) % nk
        nphi = 0.125 * (
            nphi + nphi[:, mx, :] + nphi[:, :, mx][:, :, :] + nphi[:, mx, :][:, :, mx]
            - np.swapaxes(nphi, 1, 2)
            - np.swapaxes(nphi[:, mx, :], 1, 2)
            - np.swapaxes(nphi[:, :, mx], 1, 2)
            - np.swapaxes(nphi[:, mx, :][:, :, mx], 1, 2)
        )
        rq = float(np.sum(phi * nphi))
        nphi /= np.linalg.norm(nphi)
        diff = float(np.linalg.norm(nphi - phi))
        phi = nphi
        if abs(rq - eig) < 1e-11 * (1.0 + abs(rq)) and diff < 1e-9:
            eig = rq
            break
        eig = rq
    return {
        "lam_d": eig,
        "P0_raw": P0_raw,
        "P0_tail": P0_tail,
        "mu": mu,
        "filling": filling(mu, sig),
        "max_im_sigma": float(np.max(np.abs(sig.imag))),
    }


def spectral_moments_static(chi0: float, w: float, T: float) -> dict[str, float]:
    g2 = 0.5 * chi0 * w
    return {
        "area": g2,
        "equal_time": g2 / float(np.tanh(w / (2.0 * T))),
        "static": chi0,
        "fsum": g2 * w,
    }


def spectral_moments_area(poles: list[tuple[float, float]], T: float) -> dict[str, float]:
    return {
        "area": sum(g for g, _ in poles),
        "equal_time": sum(g / float(np.tanh(w / (2.0 * T))) for g, w in poles),
        "static": sum(2.0 * g / w for g, w in poles),
        "fsum": sum(g * w for g, w in poles),
    }


def main() -> None:
    assert BIN.exists(), f"Missing compiled binary {BIN}"
    t1 = json.loads((ROOT / "data" / "results_t1.json").read_text())
    t2 = json.loads((ROOT / "data" / "results_t2.json").read_text())
    t3 = json.loads((ROOT / "data" / "results_t3.json").read_text())

    # 1. C++17 crosscheck
    cc_proc = subprocess.run([str(BIN), "--crosscheck"], check=True, capture_output=True, text=True)
    cc = json.loads(cc_proc.stdout)

    # Compare against Python T1, T2, T3, and independent Python 2D Nk=16/N=24
    py2d = python_2d_crosscheck()
    c1 = cc["t1"]
    m1 = t1["br_curves"]["-1.00"]
    m85 = t1["br_curves"]["-0.85"]

    # Helper to compute exact BR point values at matching w/T from prove_theorem_1
    from prove_theorem_1 import br_derivative
    _, _, _, _, dl_m1_6, _, _, dp_m1_6 = br_derivative(-1.0, [(m1["g2c"], 0.30)], 0.05, np.array([0.30]), 400)
    _, _, _, _, dl_85_pts, _, _, _ = br_derivative(-0.85, [(m85["g2c"], 0.30)], 0.05, np.array([0.02, 0.30, 1.00]), 400)

    errs_t1 = {
        "g2c_m1": abs(c1["g2c_m1"] - m1["g2c"]),
        "P0_m1": abs(c1["P0_m1"] - m1["P0_N400"]),
        "Z0_m1": abs(c1["Z0_m1"] - m1["Z0"]),
        "g2c_85": abs(c1["g2c_85"] - m85["g2c"]),
        "P0_85": abs(c1["P0_85"] - m85["P0_N400"]),
        "Z0_85": abs(c1["Z0_85"] - m85["Z0"]),
        "dlam_m1_w6T": abs(c1["dlam_m1_w6T"] - float(dl_m1_6[0])),
        "dP0_m1_w6T": abs(c1["dP0_m1_w6T"] - float(dp_m1_6[0])),
        "dlam_85_w04T": abs(c1["dlam_85_w04T"] - float(dl_85_pts[0])),
        "dlam_85_w6T": abs(c1["dlam_85_w6T"] - float(dl_85_pts[1])),
        "dlam_85_w20T": abs(c1["dlam_85_w20T"] - float(dl_85_pts[2])),
        "Lambda_g10000_wb6T": abs(c1["Lambda_g10000_wb6T"] - t1["strong_coupling_ceiling"][3]["Lambda_g10000"]),
    }
    d2a = t2["finite_3pole_demos"]["area"]
    errs_t2 = {
        "g1": abs(cc["t2_area_3pole"]["g1"] - d2a["poles_1"][0]["g2"]),
        "g3": abs(cc["t2_area_3pole"]["g3"] - d2a["poles_1"][1]["g2"]),
        "P0_2": abs(cc["t2_area_3pole"]["P0_2"] - d2a["P0_2"]),
        "Tc1": abs(cc["t2_area_3pole"]["Tc1"] - d2a["Tc1"]),
        "Tc2": abs(cc["t2_area_3pole"]["Tc2"] - d2a["Tc2"]),
    }
    d3s = t3["single_mode_demos"]["-0.85"]
    errs_t3 = {
        "w2": abs(cc["t3_flat_static"]["w2"] - d3s["w2"]),
        "P0_1": abs(cc["t3_flat_static"]["P0_1"] - d3s["P0_1"]),
        "P0_2": abs(cc["t3_flat_static"]["P0_2"] - d3s["P0_2"]),
        "lam1_Ts": abs(cc["t3_flat_static"]["lam1_Ts"] - d3s["lam_d_1_at_T_star"]),
        "lam2_Ts": abs(cc["t3_flat_static"]["lam2_Ts"] - d3s["lam_d_2_at_T_star"]),
        "Tc1": abs(cc["t3_flat_static"]["Tc1"] - d3s["Tc1"]),
        "Tc2": abs(cc["t3_flat_static"]["Tc2"] - d3s["Tc2"]),
    }
    c4 = cc["t4_nk16_n24"]
    errs_t4 = {
        "lam_d": abs(c4["lam_d"] - py2d["lam_d"]),
        "P0_raw": abs(c4["P0_raw"] - py2d["P0_raw"]),
        "P0_tail": abs(c4["P0_tail"] - py2d["P0_tail"]),
        "mu": abs(c4["mu"] - py2d["mu"]),
        "filling": abs(c4["filling"] - py2d["filling"]),
        "max_im_sigma": abs(c4["max_im_sigma"] - py2d["max_im_sigma"]),
    }
    max_t1 = max(errs_t1.values())
    max_t2 = max(errs_t2.values())
    max_t3 = max(errs_t3.values())
    max_t4 = max(errs_t4.values())
    assert max_t1 < 1e-10, f"T1 mismatch: {errs_t1}"
    assert max_t2 < 1e-10, f"T2 mismatch: {errs_t2}"
    assert max_t3 < 1e-9, f"T3 mismatch: {errs_t3}"
    assert max_t4 < 1e-8, f"T4 2D mismatch: {errs_t4}"

    cc_out = {
        "cpp": cc,
        "python_2d_nk16_n24": py2d,
        "abs_errors": {"T1": errs_t1, "T2": errs_t2, "T3": errs_t3, "T4_2d": errs_t4},
        "max_abs_errors": {"T1": max_t1, "T2": max_t2, "T3": max_t3, "T4_2d": max_t4},
    }
    (ROOT / "data" / "crosscheck_cpp.json").write_text(json.dumps(cc_out, indent=2, sort_keys=True) + "\n")
    print(f"C++17 crosscheck PASS: T1={max_t1:.2e}, T2={max_t2:.2e}, T3={max_t3:.2e}, T4_2d={max_t4:.2e}")

    # 2. Full 2D square-lattice linearized Eliashberg run
    l2d_proc = subprocess.run([str(BIN), "--lattice2d"], capture_output=True, text=True)
    if l2d_proc.returncode != 0:
        sys.stderr.write(f"eliashberg_2d --lattice2d failed rc={l2d_proc.returncode}\nSTDERR:\n{l2d_proc.stderr}\n")
        raise SystemExit(l2d_proc.returncode)
    l2d = json.loads(l2d_proc.stdout)

    # Annotate exact moments for static-matched shift and 3-pole fixed-(area, P0) shift
    Ts = l2d["model"]["T_star"]
    chi0 = l2d["model"]["chi0"]
    sm = l2d["static_matched_shift"]
    m1_s = spectral_moments_static(chi0, sm["w1"], Ts)
    m2_s = spectral_moments_static(chi0, sm["w2"], Ts)
    sm["moments_1"] = m1_s
    sm["moments_2"] = m2_s
    sm["moment_ratios_2_over_1"] = {k: m2_s[k] / m1_s[k] for k in m1_s}

    a3 = l2d["area_3pole_2d"]
    ma1 = spectral_moments_area([(a3["a1"], a3["wa1"]), (a3["a3"], a3["wa3"])], Ts)
    ma2 = spectral_moments_area([(a3["a_tot"], a3["wa2"])], Ts)
    a3["moments_1"] = ma1
    a3["moments_2"] = ma2
    a3["moment_ratios_2_over_1"] = {k: ma2[k] / ma1[k] for k in ma1}
    a_tot = a3["a_tot"]
    mean_w_2d_1 = (a3["a1"] * a3["wa1"] + a3["a3"] * a3["wa3"]) / a_tot
    a3["redistribution"] = {
        "shift_type": "two-sided pinching (NOT a low-to-high shift)",
        "is_low_to_high_shift": False,
        "w_low_to_mid": [a3["wa1"], a3["wa2"]],
        "w_high_to_mid": [a3["wa3"], a3["wa2"]],
        "a_up": a3["a1"],
        "a_down": a3["a3"],
        "frac_up_area": a3["a1"] / a_tot,
        "frac_down_area": a3["a3"] / a_tot,
        "mean_w_area_1": mean_w_2d_1,
        "mean_w_area_2": a3["wa2"],
        "mean_w_area_ratio_2_over_1": a3["wa2"] / mean_w_2d_1,
        "dominant_area_direction": "downward (high-to-low)" if a3["a3"] > a3["a1"] else "upward (low-to-high)",
    }

    # Verify key physics assertions
    assert sm["lam1_Ts"] < 1.0 and sm["lam2_Ts"] < 1.0, f"not normal state: {sm}"
    assert abs(sm["lam1_Ts"] - sm["lam1_unproj"]) < 1e-4, f"b1g mismatch 1: {sm}"
    assert abs(sm["lam2_Ts"] - sm["lam2_unproj"]) < 1e-4, f"b1g mismatch 2: {sm}"
    assert sm["lam2_Ts"] > sm["lam1_Ts"], f"lam2 <= lam1: {sm}"
    assert sm["Tc2"] > 0.0 and sm["Tc2"] < Ts, f"Tc2 invalid: {sm}"
    if sm["Tc1"] > 0.0:
        assert sm["Tc2"] > sm["Tc1"]
    else:
        assert sm["lam1_at_Tlo"] < 1.0
    assert abs(sm["P0_tail_1"] - sm["P0_tail_2"]) < 1e-6
    assert a3["lam2_Ts"] > a3["lam1_Ts"]
    assert abs(a3["P0_tail_1"] - a3["P0_tail_2"]) < 1e-6
    assert abs(ma1["area"] - ma2["area"]) < 1e-12
    # FM control must suppress d-wave relative to AF
    assert l2d["controls"]["fm"]["lam1"] < 0.0 and l2d["controls"]["fm"]["lam2"] < 0.0, f"FM control: {l2d['controls']['fm']}"

    l2d["theorem"] = "Theorem 4 — Full 2D square-lattice linearized Eliashberg verification with self-consistent G(k, iwn) and apples-to-apples controls"
    out_path = ROOT / "data" / "results_t4.json"
    out_path.write_text(json.dumps(l2d, indent=2, sort_keys=True) + "\n")
    print(f"Wrote {out_path}")
    tc1_s = f"{sm['Tc1']:.5f}" if sm["Tc1"] > 0 else f"<{sm['T_lo']:.3f} (lam={sm['lam1_at_Tlo']:.3f})"
    print(f"  2D static-matched [xi={l2d['model']['xi_corr']}, chi0={chi0}, T*={Ts}]: w={sm['w1']}->{sm['w2']:.4f}, lam(T*): {sm['lam1_Ts']:.4f}->{sm['lam2_Ts']:.4f}, Tc1={tc1_s}, Tc2={sm['Tc2']:.5f}")
    print(
        f"  2D 3-pole pinch fixed-(area,P0) [a={a3['a_tot']}]: a1={a3['a1']:.4f} "
        f"({a3['redistribution']['frac_up_area']*100:.2f}% up {a3['wa1']}->{a3['wa2']}), "
        f"a3={a3['a3']:.4f} ({a3['redistribution']['frac_down_area']*100:.2f}% down {a3['wa3']}->{a3['wa2']}), "
        f"<w> {a3['redistribution']['mean_w_area_1']:.3f}->{a3['wa2']:.2f}, "
        f"lam(T*): {a3['lam1_Ts']:.4f}->{a3['lam2_Ts']:.4f}"
    )
    print(f"  Controls: FM=({l2d['controls']['fm']['lam1']:.4f},{l2d['controls']['fm']['lam2']:.4f}), IC=({l2d['controls']['ic']['lam1']:.4f},{l2d['controls']['ic']['lam2']:.4f}), bareG0=({l2d['controls']['bare_G0']['lam1']:.4f},{l2d['controls']['bare_G0']['lam2']:.4f})")


if __name__ == "__main__":
    main()
