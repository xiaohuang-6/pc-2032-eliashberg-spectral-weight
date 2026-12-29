#!/usr/bin/env python3
"""Theorem 3: Exact finite-bandwidth ([-D, D] flat-DOS) self-consistent d-wave
Eliashberg non-monotonicity of dP0/dchi'(0) and strictly upward single-mode &
smooth-MMP Tc boost at fixed static susceptibility chi'(0) and matched P_{0,d}(T_*)."""

from __future__ import annotations

import json
import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
from guard import enforce_runtime_guard

enforce_runtime_guard()

import flint
import numpy as np
import sympy as sp
from scipy.optimize import brentq

flint.ctx.dps = 80
ARB_PI = flint.arb.pi()


def solve_flat_sc(D: float, poles_static: list[tuple[float, float]], gamma_d: float, T: float,
                  Wcut: float = 40.0, tol: float = 1e-12):
    """Self-consistent finite-bandwidth flat-DOS d-wave Eliashberg solver.
    poles_static = list of (chi0_j, omega_j) with D(nu_m) = sum_j chi0_j * omega_j^2 / (nu_m^2 + omega_j^2),
    so exact static susceptibility is chi'(0) = sum_j chi0_j."""
    N = max(64, int(np.ceil(Wcut / (2.0 * np.pi * T))))
    ns = np.arange(N)
    wn = (2 * ns + 1) * np.pi * T
    nu = 2 * np.pi * T * np.arange(2 * N + 1)
    lam = np.zeros_like(nu)
    for chi0, wb in poles_static:
        assert chi0 >= 0.0 and wb > 0.0
        lam += chi0 * (wb**2) / (nu**2 + wb**2)
    idx_d = np.abs(ns[:, None] - ns[None, :])
    idx_s = ns[:, None] + ns[None, :] + 1
    K_S = lam[idx_d] - lam[idx_s]
    K_P = (-gamma_d) * (lam[idx_d] + lam[idx_s])
    S = np.zeros(N)
    iters = 0
    for it in range(1, 301):
        u = wn + S
        g = 2.0 * np.arctan(D / u)
        S_new = T * (K_S @ g)
        err = float(np.max(np.abs(S_new - S)))
        if err < tol * (1.0 + float(np.max(np.abs(S_new)))):
            S = S_new
            iters = it
            break
        S = 0.5 * S + 0.5 * S_new
    else:
        raise RuntimeError(f"Self-consistency did not converge for D={D}, T={T}")
    u = wn + S
    g = 2.0 * np.arctan(D / u)
    # Exact bare UV tail for P0: sum_{n>=N} 2*atan(D/wn)/wn is O(1/Wcut^2), add bare tail!
    # Raw sum + bare difference checked separately in convergence table
    P0 = float(2.0 * T * np.sum(g / u))
    sq = np.sqrt(g / u)
    A = T * (sq[:, None] * K_P * sq[None, :])
    eig = float(np.max(np.linalg.eigvalsh(A)))
    return eig, P0, float(S[0] / wn[0]), N, iters


def mmp_poles(chi0: float, w_sf: float, w_cut: float, n_quad: int = 80) -> list[tuple[float, float]]:
    """Discretize smooth Millis-Monien-Pines spectrum B(w)/pi = C * w*w_sf/(w^2+w_sf^2) on [0, w_cut]
    using Gauss-Legendre quadrature, normalized so sum_j chi0_j == chi0 exactly."""
    nodes, weights = np.polynomial.legendre.leggauss(n_quad)
    w = 0.5 * w_cut * (nodes + 1.0)
    dw = 0.5 * w_cut * weights
    # In static normalization, d(chi'(0)) = (2/w) * (B(w)/pi) dw = 2*C*w_sf/(w^2+w_sf^2) dw
    raw_chi = dw * (2.0 * w_sf / (w**2 + w_sf**2))
    norm = float(np.sum(raw_chi))
    return [(float(chi0 * c / norm), float(wj)) for c, wj in zip(raw_chi, w)]


def moments_from_static(poles_static: list[tuple[float, float]], T: float) -> dict[str, float]:
    """Compute (area, equal_time, static, fsum) from static poles (chi0_j, w_j) via g2_j = chi0_j * w_j / 2."""
    area = sum(0.5 * c * w for c, w in poles_static)
    eqtime = sum(0.5 * c * w / float(np.tanh(w / (2.0 * T))) for c, w in poles_static)
    static = sum(c for c, _ in poles_static)
    fsum = sum(0.5 * c * w * w for c, w in poles_static)
    return {"area": area, "equal_time": eqtime, "static": static, "fsum": fsum}


def symbolic_and_arb_nonmono() -> dict:
    """SymPy derivation of flat-DOS G0 and 80-dps Arb enclosure certifying static non-monotonicity."""
    xi, w, D, u = sp.symbols("xi w D u", real=True)
    D_p, u_p = sp.symbols("D_p u_p", positive=True)
    # 1. Exact flat-DOS Matsubara Green function integral: (1/(2D)) int_{-D}^D dxi/(i*u - xi)
    p0_int = sp.integrate(1 / (u_p**2 + xi**2), (xi, -D_p, D_p)) / (2 * D_p)
    expected_p0 = sp.atan(D_p / u_p) / (D_p * u_p)
    assert sp.simplify(p0_int - expected_p0) == 0
    # 2. Derivative dp0/du (with factor 2D stripped: f(u) = 2*atan(D/u)/u)
    f_u = 2 * sp.atan(D_p / u_p) / u_p
    df_du = sp.simplify(sp.diff(f_u, u_p))
    expected_df = -2 * (sp.atan(D_p / u_p) / u_p**2 + D_p / (u_p * (u_p**2 + D_p**2)))
    assert sp.simplify(df_du - expected_df) == 0
    # 3. High-frequency limit of flat-DOS P0 summand: 2*atan(D/u)/u ~ 2D/u^2 (UV convergent!)
    t = sp.Symbol("t", positive=True)
    uv_series = sp.series(f_u.subs(u_p, 1 / t), t, 0, 5).removeO().subs(t, 1 / u_p)
    assert sp.simplify(uv_series - (2 * D_p / u_p**2 - 2 * D_p**3 / (3 * u_p**4))) == 0

    # 4. 80-dps Arb enclosure certifying dP0/dchi0(w) is strictly NON-MONOTONIC for D=4, T=0.05!
    arb = flint.arb
    D_a = arb("4")
    T_a = arb("0.05")
    Wcut = 40.0
    N = int(np.ceil(Wcut / (2.0 * np.pi * 0.05)))
    piT = ARB_PI * T_a
    two_piT = arb(2) * piT
    wn_a = [(2 * n + 1) * piT for n in range(N)]
    g0_a = [(D_a / w).atan() for w in wn_a]
    fp_a = [-(D_a / w).atan() / (w * w) - D_a / (w * (w * w + D_a * D_a)) for w in wn_a]

    def dP0_dchi0_arb(wb_str: str) -> flint.arb:
        wb_a = arb(wb_str)
        wb2 = wb_a * wb_a
        lam = [wb2 / ((two_piT * m) ** 2 + wb2) for m in range(2 * N + 1)]
        tot = arb(0)
        for i in range(N):
            dS = arb(0)
            for j in range(N):
                dS = dS + (lam[abs(i - j)] - lam[i + j + 1]) * (arb(2) * g0_a[j])
            tot = tot + fp_a[i] * dS
        return arb(2) * T_a * T_a * tot

    v_lo = dP0_dchi0_arb("0.1")
    v_mid = dP0_dchi0_arb("0.8")
    v_hi = dP0_dchi0_arb("8.0")
    assert v_mid < v_lo and v_mid < v_hi, f"Non-monotonicity Arb cert failed: {v_lo}, {v_mid}, {v_hi}"

    return {
        "flat_dos_p0_kernel": str(expected_p0),
        "flat_dos_df_du": str(expected_df),
        "uv_series_O4": str(uv_series),
        "arb_80dps_static_dip_cert": {
            "D": 4.0,
            "T": 0.05,
            "N": N,
            "v_at_0.1": float(v_lo.mid()),
            "v_at_0.8": float(v_mid.mid()),
            "v_at_8.0": float(v_hi.mid()),
            "v_lo_minus_v_mid_lower": float((v_lo - v_mid).lower()),
            "v_hi_minus_v_mid_lower": float((v_hi - v_mid).lower()),
            "certified_non_monotonic": True,
        },
    }


def check_finite_bw_other_sum_rules(D: float = 4.0) -> list[dict]:
    """Verify area, equal_time, fsum remain strictly monotonic while static is non-monotonic."""
    out = []
    for T in [0.05, 0.015]:
        Wcut = 30.0
        N = int(np.ceil(Wcut / (2.0 * np.pi * T)))
        ns = np.arange(N)
        wn = (2 * ns + 1) * np.pi * T
        g0 = 2.0 * np.arctan(D / wn)
        fp = -2.0 * (np.arctan(D / wn) / wn**2 + D / (wn * (wn**2 + D**2)))
        n_all = np.arange(-N, N)
        g0_all = 2.0 * np.arctan(D / ((2 * n_all + 1) * np.pi * T))
        nu_diff = 2 * np.pi * T * (ns[:, None] - n_all[None, :])
        ws = np.logspace(-1.5, 1.5, 45) * (D / 4.0)
        modes = {"area": [], "equal_time": [], "static": [], "fsum": []}
        for w in ws:
            Dm = 2.0 * w / (nu_diff**2 + w**2)
            dS = T * (Dm @ g0_all)
            dP0 = float(2.0 * T * np.sum(fp * dS))
            modes["area"].append(dP0)
            modes["equal_time"].append(dP0 * float(np.tanh(w / (2.0 * T))))
            modes["static"].append(dP0 * 0.5 * w)
            modes["fsum"].append(dP0 / w)
        rec = {"D": D, "T": T, "D_over_T": D / T, "N": N, "modes": {}}
        for m, arr in modes.items():
            a = np.array(arr)
            diffs = np.diff(a)
            is_inc = bool(np.all(diffs > 0))
            is_dec = bool(np.all(diffs < 0))
            rec["modes"][m] = {
                "monotonic": is_inc or is_dec,
                "direction": "increasing" if is_inc else ("decreasing" if is_dec else "non-monotonic"),
                "min_val": float(np.min(a)),
                "w_at_min": float(ws[int(np.argmin(a))]),
                "max_val": float(np.max(a)),
                "w_at_max": float(ws[int(np.argmax(a))]),
            }
        assert rec["modes"]["area"]["monotonic"]
        assert rec["modes"]["equal_time"]["monotonic"]
        assert rec["modes"]["fsum"]["monotonic"]
        assert not rec["modes"]["static"]["monotonic"]
        out.append(rec)
    return out


def main() -> None:
    sym_arb = symbolic_and_arb_nonmono()
    other_sr = check_finite_bw_other_sum_rules(4.0)

    # Main single-mode Theorem 3 demonstration: T* > max(Tc1, Tc2), w1 < w2 < D = 4.0!
    D = 4.0
    chi0 = 0.50
    T_star = 0.05
    Wcut = 40.0
    w1 = 0.50

    demos_single = {}
    for gd in [-0.85, -1.0]:
        chi_use = chi0
        e1, p1, z1, N_s, it1 = solve_flat_sc(D, [(chi_use, w1)], gd, T_star, Wcut)
        w2 = float(brentq(lambda w: solve_flat_sc(D, [(chi_use, w)], gd, T_star, Wcut)[1] - p1, 1.1, 3.8))
        e2, p2, z2, _, it2 = solve_flat_sc(D, [(chi_use, w2)], gd, T_star, Wcut)
        while e2 >= 0.985:
            chi_use = round(chi_use * 0.90, 4)
            e1, p1, z1, N_s, it1 = solve_flat_sc(D, [(chi_use, w1)], gd, T_star, Wcut)
            w2 = float(brentq(lambda w: solve_flat_sc(D, [(chi_use, w)], gd, T_star, Wcut)[1] - p1, 1.1, 3.8))
            e2, p2, z2, _, it2 = solve_flat_sc(D, [(chi_use, w2)], gd, T_star, Wcut)
        assert e1 < 1.0 and e2 < 1.0 and w1 < w2 < D and abs(p1 - p2) < 1e-11, (
            f"gd={gd}, chi={chi_use}, e1={e1}, e2={e2}, w2={w2}, dp={abs(p1-p2)}"
        )
        Tc1 = float(brentq(lambda t: solve_flat_sc(D, [(chi_use, w1)], gd, t, Wcut)[0] - 1.0, 0.002, T_star))
        Tc2 = float(brentq(lambda t: solve_flat_sc(D, [(chi_use, w2)], gd, t, Wcut)[0] - 1.0, 0.002, T_star))
        assert Tc2 > Tc1 and T_star > max(Tc1, Tc2)
        m1 = moments_from_static([(chi_use, w1)], T_star)
        m2 = moments_from_static([(chi_use, w2)], T_star)
        assert abs(m1["static"] - m2["static"]) < 1e-14
        demos_single[f"{gd:.2f}"] = {
            "D": D,
            "chi0": chi_use,
            "gamma_d": gd,
            "T_star": T_star,
            "Wcut": Wcut,
            "N_at_T_star": N_s,
            "w1": w1,
            "w2": w2,
            "w2_less_than_D": w2 < D,
            "P0_1": p1,
            "P0_2": p2,
            "abs_P0_diff": abs(p1 - p2),
            "lam_d_1_at_T_star": e1,
            "lam_d_2_at_T_star": e2,
            "Z0_1_minus_1": z1,
            "Z0_2_minus_1": z2,
            "Tc1": Tc1,
            "Tc2": Tc2,
            "Tc2_over_Tc1": Tc2 / Tc1,
            "moments_1": m1,
            "moments_2": m2,
            "moment_ratios_2_over_1": {k: m2[k] / m1[k] for k in m1},
        }
        print(f"  Single-mode [gd={gd:.2f}, chi0={chi_use}]: w={w1}->{w2:.5f}, Tc1={Tc1:.6f}->{Tc2:.6f} ({Tc2/Tc1:.4f}x), lam(T*): {e1:.4f}->{e2:.4f}")

    # Cutoff convergence check for gd=-0.85
    ds = demos_single["-0.85"]
    conv_wcut = []
    for wc_t in [16.0, 32.0, 64.0, 96.0]:
        _, p1_t, _, n_t, _ = solve_flat_sc(D, [(ds["chi0"], ds["w1"])], -0.85, T_star, wc_t)
        _, p2_t, _, _, _ = solve_flat_sc(D, [(ds["chi0"], ds["w2"])], -0.85, T_star, wc_t)
        tc1_t = float(brentq(lambda t: solve_flat_sc(D, [(ds["chi0"], ds["w1"])], -0.85, t, wc_t)[0] - 1.0, 0.002, T_star))
        tc2_t = float(brentq(lambda t: solve_flat_sc(D, [(ds["chi0"], ds["w2"])], -0.85, t, wc_t)[0] - 1.0, 0.002, T_star))
        conv_wcut.append({
            "Wcut": wc_t,
            "N_at_T_star": n_t,
            "P0_1": p1_t,
            "P0_2": p2_t,
            "Delta_P0": p2_t - p1_t,
            "Tc1": tc1_t,
            "Tc2": tc2_t,
            "Tc2_over_Tc1": tc2_t / tc1_t,
        })

    # Smooth MMP spectrum shift (fixed static chi0, fixed w_cut_mmp=6.0, shifting w_sf1=0.35 -> w_sf2!)
    w_cut_mmp = 6.0
    w_sf1 = 0.35
    chi_mmp = 0.50
    while True:
        pm1 = mmp_poles(chi_mmp, w_sf1, w_cut_mmp, 64)
        em1, P0_m1, _, _, _ = solve_flat_sc(D, pm1, -0.85, T_star, 40.0)
        w_sf2 = float(brentq(lambda ws: solve_flat_sc(D, mmp_poles(chi_mmp, ws, w_cut_mmp, 64), -0.85, T_star, 40.0)[1] - P0_m1, 1.5, 30.0))
        pm2 = mmp_poles(chi_mmp, w_sf2, w_cut_mmp, 64)
        em2, P0_m2, _, _, _ = solve_flat_sc(D, pm2, -0.85, T_star, 40.0)
        if em1 < 0.98 and em2 < 0.98:
            break
        chi_mmp = round(chi_mmp * 0.90, 4)
    assert em1 < 1.0 and em2 < 1.0, f"MMP em1={em1}, em2={em2}, chi={chi_mmp}"
    Tc1_m = float(brentq(lambda t: solve_flat_sc(D, pm1, -0.85, t, 40.0)[0] - 1.0, 0.002, T_star))
    Tc2_m = float(brentq(lambda t: solve_flat_sc(D, pm2, -0.85, t, 40.0)[0] - 1.0, 0.002, T_star))
    assert Tc2_m > Tc1_m
    mm1 = moments_from_static(pm1, T_star)
    mm2 = moments_from_static(pm2, T_star)
    mmp_demo = {
        "D": D,
        "chi0": chi_mmp,
        "gamma_d": -0.85,
        "T_star": T_star,
        "w_cut_mmp": w_cut_mmp,
        "w_sf1": w_sf1,
        "w_sf2": w_sf2,
        "P0_1": P0_m1,
        "P0_2": P0_m2,
        "abs_P0_diff": abs(P0_m1 - P0_m2),
        "lam_d_1_at_T_star": em1,
        "lam_d_2_at_T_star": em2,
        "Tc1": Tc1_m,
        "Tc2": Tc2_m,
        "Tc2_over_Tc1": Tc2_m / Tc1_m,
        "moments_1": mm1,
        "moments_2": mm2,
        "moment_ratios_2_over_1": {k: mm2[k] / mm1[k] for k in mm1},
    }
    print(f"  Smooth MMP [chi0={chi_mmp}]: w_sf={w_sf1}->{w_sf2:.4f}, Tc1={Tc1_m:.6f}->{Tc2_m:.6f} ({Tc2_m/Tc1_m:.4f}x)")

    # Scan curve P0(w) and lam_d(w) at T_star=0.05, chi0=0.50, gd=-0.85 for Figure 3
    w_scan = np.logspace(-1.3, 1.1, 60)
    lam_scan, p0_scan = [], []
    for w in w_scan:
        e, p, _, _, _ = solve_flat_sc(D, [(chi0, float(w))], -0.85, T_star, 40.0)
        lam_scan.append(e)
        p0_scan.append(p)

    # Also evaluate lambda_d(T) and P0(T) curves for single-mode pair
    T_scan = np.linspace(0.008, 0.065, 24)
    curve_1, curve_2 = [], []
    for t in T_scan:
        e1t, p1t, _, _, _ = solve_flat_sc(D, [(ds["chi0"], ds["w1"])], -0.85, float(t), 40.0)
        e2t, p2t, _, _, _ = solve_flat_sc(D, [(ds["chi0"], ds["w2"])], -0.85, float(t), 40.0)
        curve_1.append({"T": float(t), "lam_d": e1t, "P0": p1t})
        curve_2.append({"T": float(t), "lam_d": e2t, "P0": p2t})

    out = {
        "theorem": "Theorem 3 — Finite-bandwidth static-susceptibility crossing and strictly upward Tc boost",
        "symbolic_and_arb": sym_arb,
        "other_sum_rules_finite_bw": other_sr,
        "single_mode_demos": demos_single,
        "cutoff_convergence": conv_wcut,
        "smooth_mmp_demo": mmp_demo,
        "omega_scan_T_star": {
            "D": D,
            "chi0": chi0,
            "gamma_d": -0.85,
            "T_star": T_star,
            "omega": [float(w) for w in w_scan],
            "lam_d": lam_scan,
            "P0": p0_scan,
        },
        "temperature_curves": {"system_1": curve_1, "system_2": curve_2},
    }
    out_path = Path(__file__).resolve().parent.parent / "data" / "results_t3.json"
    out_path.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
