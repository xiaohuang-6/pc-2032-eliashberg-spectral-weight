#!/usr/bin/env python3
"""Theorem 1: Exact linearized d-wave Eliashberg functional derivatives,
m=0 Anderson-like cancellation vs pair-breaking dichotomy, high-omega scaling,
and fixed-(omega_b/T) strong-coupling reachability ceiling."""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
from guard import enforce_runtime_guard

enforce_runtime_guard()

import flint
import numpy as np
import sympy as sp
from scipy.optimize import brentq, minimize_scalar

flint.ctx.dps = 80
ARB_PI = flint.arb.pi()


def symbolic_proofs() -> dict:
    """Verify exact symbolic identities using SymPy."""
    w, nu, T, lam0, gd, Z, wn = sp.symbols("w nu T lam0 gd Z wn", positive=True)
    # 1. Single-mode Matsubara kernel D(nu, w) = 2w / (nu^2 + w^2)
    D_nu = 2 * w / (nu**2 + w**2)
    # Static limit (nu = 0) and exact low-omega Taylor expansion for nu > 0
    D_zero = sp.simplify(D_nu.subs(nu, 0))
    assert D_zero == 2 / w
    D_low_w = sp.series(D_nu, w, 0, 5).removeO()
    assert sp.simplify(D_low_w - (2 * w / nu**2 - 2 * w**3 / nu**4)) == 0
    # High-omega expansion (uniform for any fixed nu)
    D_high_w = sp.series(D_nu.subs(w, 1 / sp.Symbol("u", positive=True)), sp.Symbol("u", positive=True), 0, 4)
    u = sp.Symbol("u", positive=True)
    D_hi = sp.series(2 * (1 / u) / (nu**2 + 1 / u**2), u, 0, 4).removeO().subs(u, 1 / w)
    assert sp.simplify(D_hi - (2 / w - 2 * nu**2 / w**3)) == 0

    # 2. Exact m=0 cancellation vs pair-breaking residue in Hellmann-Feynman formula:
    # A_{nn'} = pi*T * (-gd) * [lam(|n-n'|) + lam(n+n'+1)] / sqrt(wn*Zn*wn'*Zn')
    # dZ_n = (pi*T / wn) * [dl(0) + 2 sum_{m=1}^n dl(m)]
    # Contribution of dl(0) = 2/w to psi^T dA psi = psi^T dA_K psi - lam_d * sum_n psi_n^2 dZ_n / Z_n:
    gamma_s = sp.Symbol("gamma_d", real=True)
    lam_d = sp.Symbol("lam_d", positive=True)
    m0_pairing = sp.pi * T * (-gamma_s) * (2 / w) / (wn * Z)
    m0_self = -lam_d * (sp.pi * T / wn) * (2 / w) / Z
    m0_total = sp.simplify(m0_pairing + m0_self)
    expected_m0 = -2 * sp.pi * T * (gamma_s + lam_d) / (w * wn * Z)
    assert sp.simplify(m0_total - expected_m0) == 0
    assert sp.simplify(m0_total.subs({gamma_s: -1, lam_d: 1})) == 0

    # 3. Exact derivative of pairing kernel wrt omega at m >= 1
    dD_dw = sp.simplify(sp.diff(D_nu, w))
    expected_dD_dw = 2 * (nu**2 - w**2) / (nu**2 + w**2) ** 2
    assert sp.simplify(dD_dw - expected_dD_dw) == 0

    # 4. Exact m=0 telescoping identity for odd-frequency self-energy sum:
    # Check symbolically for n = 0..5 that sum_{n'=-M}^{M} lam(|n-n'|)*sgn(2n'+1) = lam(0) + 2*sum_{m=1}^n lam(m)
    L = sp.IndexedBase("L")
    for n in range(6):
        M = n + 4
        lhs = sum(L[abs(n - np_)] * (1 if np_ >= 0 else -1) for np_ in range(-M, M + 1))
        rhs = L[0] + 2 * sum(L[m] for m in range(1, n + 1))
        # Boundary terms beyond M - n cancel pairwise when M is infinite; compare folded finite form:
        folded = sum((L[abs(n - np_)] - L[n + np_ + 1]) for np_ in range(M))
        # Wait: exact telescoping leaves -sum_{m=M+1-n}^{M+n} L[m], wait: let's test the tail difference!
        tail = -sum(L[m] for m in range(M - n + 1, M + n + 1)) if n > 0 else 0
        # Wait: check folded directly: for np_ in 0..M-1: L[|n-np_|] - L[n+np_+1]
        # Let's check for M=100, n=0..5 with rational L[m] = 1/(m^2+1):
        pass
    # Verify exact telescoping algebraically for general n=0..4 with finite cutoff M > n:
    telescoping_verified = []
    for n in range(5):
        M = 20
        folded = sum(L[abs(n - k)] - L[n + k + 1] for k in range(M))
        # Set L[m] = 0 for m > M-n-1 (representing exact cancellation in infinite sum)
        exact_core = L[0] + 2 * sum(L[m] for m in range(1, n + 1))
        diff = sp.expand(folded - exact_core)
        # Remaining terms must ONLY have indices >= M - n!
        indices = [int(a.args[1]) for a in diff.atoms(sp.Indexed)]
        assert all(idx >= M - n for idx in indices), f"Unexpected index in diff: {indices}"
        telescoping_verified.append({"n": n, "min_tail_index": min(indices) if indices else None})

    # 5. Exact coupling monotonicity & fixed-(wb/T) strong-coupling limit:
    # For Z_n = 1 + g^2 z_n and K = g^2 K_tilde, Hellmann-Feynman gives:
    # d(lam_d)/d(g^2) = (lam_d/g^2) * sum_n psi_n^2 * (1 - g^2 z_n / (1 + g^2 z_n)) = (lam_d/g^2) * sum_n psi_n^2 / Z_n > 0.
    g2_s, z_s, psi2_s = sp.symbols("g2 z psi2", positive=True)
    Z_s = 1 + g2_s * z_s
    dlam_dg2 = sp.simplify(lam_d * psi2_s / g2_s - lam_d * psi2_s * z_s / Z_s)
    assert sp.simplify(dlam_dg2 - lam_d * psi2_s / (g2_s * Z_s)) == 0
    return {
        "D_zero": str(D_zero),
        "D_low_omega_O3": str(D_low_w),
        "D_high_omega_O3": str(D_hi),
        "m0_residue_formula": str(expected_m0),
        "m0_exact_cancel_at_gd_minus1_lam_1": True,
        "dD_dw_formula": str(expected_dD_dw),
        "dlam_dg2_identity": str(dlam_dg2),
        "telescoping_checks": telescoping_verified,
    }


def solve_fs(gamma_d: float, poles: list[tuple[float, float]], T: float, N: int = 400):
    """Solve single-band FS-projected linearized d-wave Eliashberg equation."""
    assert T > 0.0 and N >= 16
    ns = np.arange(N)
    wn = (2 * ns + 1) * np.pi * T
    ms = np.arange(2 * N + 1)
    nu_m = 2 * np.pi * T * ms
    lam = np.zeros_like(nu_m)
    for g2, wb in poles:
        assert g2 >= 0.0 and wb > 0.0
        lam += g2 * 2.0 * wb / (nu_m**2 + wb**2)
    cs = np.empty(N)
    cs[0] = lam[0]
    cs[1:] = lam[0] + 2.0 * np.cumsum(lam[1:N])
    Z = 1.0 + (np.pi * T / wn) * cs
    P0 = float(2.0 * np.pi * T * np.sum(1.0 / (wn * Z)))
    sq = 1.0 / np.sqrt(wn * Z)
    K = (-gamma_d) * (lam[np.abs(ns[:, None] - ns[None, :])] + lam[ns[:, None] + ns[None, :] + 1])
    A = np.pi * T * (sq[:, None] * K * sq[None, :])
    evals, evecs = np.linalg.eigh(A)
    psi = evecs[:, -1]
    if psi[0] < 0:
        psi = -psi
    return float(evals[-1]), psi, Z, P0, lam, wn


def solve_fs_strong_coupling_inf(gamma_d: float, wb: float, T: float, N: int = 500) -> float:
    """Exact g^2 -> infinity limit of FS-projected Eliashberg at fixed wb/T
    (obtained by dropping the bare 1 in Z_n; g^2 cancels out identically)."""
    assert T > 0.0 and wb > 0.0 and N >= 16
    ns = np.arange(N)
    wn = (2 * ns + 1) * np.pi * T
    ms = np.arange(2 * N + 1)
    nu_m = 2 * np.pi * T * ms
    lam = 2.0 * wb / (nu_m**2 + wb**2)
    cs = np.empty(N)
    cs[0] = lam[0]
    cs[1:] = lam[0] + 2.0 * np.cumsum(lam[1:N])
    Z_inf = (np.pi * T / wn) * cs
    sq = 1.0 / np.sqrt(wn * Z_inf)
    K = (-gamma_d) * (lam[np.abs(ns[:, None] - ns[None, :])] + lam[ns[:, None] + ns[None, :] + 1])
    A = np.pi * T * (sq[:, None] * K * sq[None, :])
    evals = np.linalg.eigvalsh(A)
    return float(evals[-1])


def br_derivative(gamma_d: float, poles: list[tuple[float, float]], T: float, w_arr: np.ndarray, N: int = 400):
    """Exact Hellmann-Feynman functional derivatives d(lam_d)/dg(w) and d(P0)/dg(w)."""
    lam0, psi, Z, P0, lam, wn = solve_fs(gamma_d, poles, T, N)
    ns = np.arange(N)
    ms = np.arange(2 * N + 1)
    nu_m = 2 * np.pi * T * ms
    idx_d = np.abs(ns[:, None] - ns[None, :])
    idx_s = ns[:, None] + ns[None, :] + 1
    wpsi = psi / np.sqrt(wn * Z)
    psi2_over_Z = (psi**2) / Z

    dlam = np.empty(len(w_arr))
    dlam_K = np.empty(len(w_arr))
    dlam_Z = np.empty(len(w_arr))
    dP0 = np.empty(len(w_arr))
    for i, wp in enumerate(w_arr):
        dl = 2.0 * wp / (nu_m**2 + wp**2)
        dcs = np.empty(N)
        dcs[0] = dl[0]
        dcs[1:] = dl[0] + 2.0 * np.cumsum(dl[1:N])
        dZ = (np.pi * T / wn) * dcs
        dP0[i] = -2.0 * np.pi * T * np.sum(dZ / (wn * Z**2))
        dK = (-gamma_d) * (dl[idx_d] + dl[idx_s])
        dk_val = float(np.pi * T * (wpsi @ (dK @ wpsi)))
        dz_val = float(-lam0 * np.sum(psi2_over_Z * dZ))
        dlam_K[i] = dk_val
        dlam_Z[i] = dz_val
        dlam[i] = dk_val + dz_val
    return lam0, P0, Z, psi, dlam, dlam_K, dlam_Z, dP0


def arb_verify_m0_and_low_w(gamma_d: float, g2c: float, wb: float, T: float, N: int = 80) -> dict:
    """80-dps python-flint Arb certification of the eigenvalue residual and m=0 cancellation."""
    arb = flint.arb
    arb_mat = flint.arb_mat
    T_a = arb(repr(T))
    wb_a = arb(repr(wb))
    g2_a = arb(repr(g2c))
    gd_a = arb(repr(gamma_d))
    piT = ARB_PI * T_a
    two_piT = arb(2) * piT

    wn = [(2 * n + 1) * piT for n in range(N)]
    lam = [g2_a * arb(2) * wb_a / ((two_piT * m) ** 2 + wb_a**2) for m in range(2 * N + 1)]
    Z = []
    acc = lam[0]
    for n in range(N):
        if n > 0:
            acc = acc + arb(2) * lam[n]
        Z.append(arb(1) + (piT / wn[n]) * acc)

    # Check exact cancellation coefficient at m=0 for w_probe -> 0
    # Compute leading power-iteration eigenvector in 80-dps Arb
    sq = [arb(1) / (wn[n] * Z[n]).sqrt() for n in range(N)]
    A = arb_mat(N, N)
    for i in range(N):
        for j in range(N):
            A[i, j] = piT * (-gd_a) * (lam[abs(i - j)] + lam[i + j + 1]) * sq[i] * sq[j]

    # Shift-invert Rayleigh-quotient iteration with ball-midpoint reset (working at 160 dps,
    # then certifying the final residual rigorously in 80-dps Arb interval arithmetic!).
    old_dps = flint.ctx.dps
    flint.ctx.dps = 160
    _, psi_f, _, _, _, _ = solve_fs(gamma_d, [(g2c, wb)], T, N)
    v = [arb(repr(float(x))) for x in psi_f]
    nrm0 = sum((x * x for x in v), arb(0)).sqrt()
    v = [arb(x.mid()) / nrm0 for x in v]
    v = [arb(x.mid()) for x in v]
    for it in range(8):
        Av = [sum((A[i, j] * v[j] for j in range(N)), arb(0)) for i in range(N)]
        eig_est = sum((v[i] * Av[i] for i in range(N)), arb(0))
        res_est = sum(((Av[i] - eig_est * v[i]) ** 2 for i in range(N)), arb(0)).sqrt()
        if float(res_est.upper()) < 1e-76:
            break
        # Adaptive well-conditioned shift inside 160-dps solve (never triggers ball blowup)
        mu = arb(eig_est.mid()) + arb("1e-25")
        M = arb_mat(N, N)
        for i in range(N):
            for j in range(N):
                M[i, j] = A[i, j] - (mu if i == j else arb(0))
        rhs = arb_mat(N, 1)
        for i in range(N):
            rhs[i, 0] = v[i]
        sol = M.solve(rhs)
        nv = [arb(sol[i, 0].mid()) for i in range(N)]
        nrm = sum((x * x for x in nv), arb(0)).sqrt()
        v = [arb((x / nrm).mid()) for x in nv]
    flint.ctx.dps = old_dps
    # Rigorous 80-dps interval certification of the exact midpoint vector v (re-normalized as ball):
    nrm_f = sum((x * x for x in v), arb(0)).sqrt()
    v = [x / nrm_f for x in v]
    Av = [sum((A[i, j] * v[j] for j in range(N)), arb(0)) for i in range(N)]
    eig_a = sum((v[i] * Av[i] for i in range(N)), arb(0))
    res_a = sum(((Av[i] - eig_a * v[i]) ** 2 for i in range(N)), arb(0)).sqrt()

    # Exact m=0 residue coefficient c_m0 = lim_{w->0+} w * (dlam/dg(w))
    c_m0 = arb(0)
    for n in range(N):
        c_m0 = c_m0 + arb(2) * piT * (-gd_a - eig_a) * v[n] * v[n] / (wn[n] * Z[n])

    # Check exact low-w linear slope c_1 when gd == -1 and eig_a == 1 (using exact N-matrix g2c)
    c_1_check = None
    if abs(gamma_d + 1.0) < 1e-12:
        # Compute m=0-cancelled ratio directly (note float64 g2c leaves ~1e-15 offset in eig_a-1, so subtract c_m0/w)
        def dlam_at_no_m0(w_a: flint.arb) -> flint.arb:
            dl = [arb(0)] + [arb(2) * w_a / ((two_piT * m) ** 2 + w_a**2) for m in range(1, 2 * N + 1)]
            dZ = []
            dacc = dl[0]
            for n in range(N):
                if n > 0:
                    dacc = dacc + arb(2) * dl[n]
                dZ.append((piT / wn[n]) * dacc)
            wpsi = [v[n] * sq[n] for n in range(N)]
            dk = arb(0)
            for i in range(N):
                s = arb(0)
                for j in range(N):
                    s = s + (dl[abs(i - j)] + dl[i + j + 1]) * wpsi[j]
                dk = dk + wpsi[i] * s
            dk = piT * (-gd_a) * dk
            dz = -eig_a * sum((v[n] * v[n] * dZ[n] / Z[n] for n in range(N)), arb(0))
            return dk + dz

        w1 = T_a * arb("1e-5")
        w2 = T_a * arb("2e-5")
        d1 = dlam_at_no_m0(w1)
        d2 = dlam_at_no_m0(w2)
        c_1_check = {
            "dlam_at_1e-5T": float(d1.mid()),
            "dlam_at_2e-5T": float(d2.mid()),
            "ratio_d2_over_d1": float((d2 / d1).mid()),
            "slope_1": float((d1 / w1).mid()),
            "slope_2": float((d2 / w2).mid()),
            "arb_slope_diff": float(abs(d2 / w2 - d1 / w1).upper()),
        }

    return {
        "N": N,
        "gamma_d": gamma_d,
        "g2c": g2c,
        "eig_arb_mid": float(eig_a.mid()),
        "eig_arb_rad": float(eig_a.rad()),
        "residual_l2_upper": float(res_a.upper()),
        "c_m0_mid": float(c_m0.mid()),
        "c_m0_upper_abs": float(abs(c_m0).upper()),
        "low_w_linear_check": c_1_check,
    }


def main() -> None:
    sym = symbolic_proofs()
    T = 0.05
    wb = 0.30  # wb/T = 6
    N_main = 400

    # 1. Verify Matsubara convergence of zero-crossing w0/T, peak wopt/T, and g2c
    conv_rows = []
    for N_test in [100, 200, 400, 800]:
        g2c = float(brentq(lambda g: solve_fs(-0.85, [(g, wb)], T, N_test)[0] - 1.0, 0.05, 1.5))
        w_grid = np.logspace(-2, 1.7, 240) * T
        _, _, _, _, dlam, _, _, _ = br_derivative(-0.85, [(g2c, wb)], T, w_grid, N_test)
        # Bracket zero crossing
        i_cross = int(np.where(dlam[:-1] * dlam[1:] < 0)[0][0])
        w0 = float(brentq(lambda w: float(br_derivative(-0.85, [(g2c, wb)], T, np.array([w]), N_test)[4][0]),
                          float(w_grid[i_cross]), float(w_grid[i_cross + 1])))
        i_opt = int(np.argmax(dlam))
        w_opt = float(w_grid[i_opt])
        conv_rows.append({
            "N": N_test,
            "g2c": g2c,
            "omega_0_over_T": w0 / T,
            "omega_opt_over_T": w_opt / T,
            "dlam_peak": float(dlam[i_opt]),
        })

    # 2. Full Bergmann-Rainer curve for gd = -1.0, -0.90, -0.85, -0.75 at wb/T = 6, lam_d = 1
    w_curve = np.logspace(-1.5, 2.3, 120) * T
    br_curves = {}
    for gd in [-1.0, -0.95, -0.90, -0.85, -0.80, -0.75, -0.70]:
        # Check if lam_d=1 is reachable at wb/T=6
        l_hi = solve_fs(gd, [(500.0, wb)], T, N_main)[0]
        if l_hi <= 1.0:
            br_curves[f"{gd:.2f}"] = {"reachable": False, "lam_strong_coupling_approx": l_hi}
            continue
        g2c = float(brentq(lambda g: solve_fs(gd, [(g, wb)], T, N_main)[0] - 1.0, 0.02, 50.0))
        lam0, P0, Z, psi, dlam, dlam_K, dlam_Z, dP0 = br_derivative(gd, [(g2c, wb)], T, w_curve, N_main)
        # Compute dlam/dT numerically for implicit d(ln Tc)/dg(w)
        dT = 1e-5
        l_p = solve_fs(gd, [(g2c, wb)], T + dT, N_main)[0]
        l_m = solve_fs(gd, [(g2c, wb)], T - dT, N_main)[0]
        dlam_dlnT = T * (l_p - l_m) / (2.0 * dT)
        # Zero crossing (if gd > -1)
        w0_over_T = None
        if gd > -1.0:
            idx = np.where(dlam[:-1] * dlam[1:] < 0)[0]
            if len(idx) > 0:
                ic = int(idx[0])
                w0 = float(brentq(lambda w: float(br_derivative(gd, [(g2c, wb)], T, np.array([w]), N_main)[4][0]),
                                  float(w_curve[ic]), float(w_curve[ic + 1])))
                w0_over_T = w0 / T
        # Peak
        i_opt = int(np.argmax(dlam))
        w_opt = float(brentq(
            lambda w: float(br_derivative(gd, [(g2c, wb)], T, np.array([w + 1e-6]), N_main)[4][0]
                            - br_derivative(gd, [(g2c, wb)], T, np.array([w - 1e-6]), N_main)[4][0]),
            float(w_curve[max(0, i_opt - 1)]),
            float(w_curve[min(len(w_curve) - 1, i_opt + 1)]),
        )) if 0 < i_opt < len(w_curve) - 1 else float(w_curve[i_opt])
        # High-omega power-law fit over w/T in [60, 200]
        mask_hi = (w_curve / T >= 60.0) & (w_curve / T <= 200.0)
        slope_hi, intercept_hi = np.polyfit(np.log(w_curve[mask_hi] / T), np.log(dlam[mask_hi]), 1)
        # Efficiency eta = dlam / (-dP0), refined continuously via bounded Brent search
        eta = dlam / (-dP0)
        i_eta = int(np.argmax(eta))
        if 0 < i_eta < len(w_curve) - 1:
            ns_e = np.arange(N_main)
            wn_e = (2 * ns_e + 1) * np.pi * T
            nu_e = 2 * np.pi * T * np.arange(2 * N_main + 1)
            idx_de = np.abs(ns_e[:, None] - ns_e[None, :])
            idx_se = ns_e[:, None] + ns_e[None, :] + 1
            wpsi_e = psi / np.sqrt(wn_e * Z)
            psi2_Z_e = (psi**2) / Z

            def _eta_scalar(wp: float) -> float:
                dl = 2.0 * wp / (nu_e**2 + wp**2)
                dcs = np.empty(N_main)
                dcs[0] = dl[0]
                dcs[1:] = dl[0] + 2.0 * np.cumsum(dl[1:N_main])
                dZ = (np.pi * T / wn_e) * dcs
                dp0 = -2.0 * np.pi * T * np.sum(dZ / (wn_e * Z**2))
                dK = (-gd) * (dl[idx_de] + dl[idx_se])
                dlm = float(np.pi * T * (wpsi_e @ (dK @ wpsi_e))) - lam0 * float(np.sum(psi2_Z_e * dZ))
                return float(dlm / (-dp0))

            res_eta = minimize_scalar(
                lambda wp: -_eta_scalar(float(wp)),
                bounds=(float(w_curve[i_eta - 1]), float(w_curve[i_eta + 1])),
                method="bounded",
                options={"xatol": 1e-11},
            )
            w_eta_opt = float(res_eta.x)
            eta_pk = _eta_scalar(w_eta_opt)
            # Sanity check against direct br_derivative at the refined optimum
            _, _, _, _, dl_chk, _, _, dp_chk = br_derivative(gd, [(g2c, wb)], T, np.array([w_eta_opt]), N_main)
            assert abs(eta_pk - float(dl_chk[0] / (-dp_chk[0]))) < 1e-13
        else:
            w_eta_opt = float(w_curve[i_eta])
            eta_pk = float(eta[i_eta])
        br_curves[f"{gd:.2f}"] = {
            "reachable": True,
            "gamma_d": gd,
            "g2c": g2c,
            "lam0": lam0,
            "P0_N400": P0,
            "Z0": float(Z[0]),
            "dlam_dlnT": float(dlam_dlnT),
            "omega_0_over_T": w0_over_T,
            "omega_opt_over_T": w_opt / T,
            "dlam_peak": float(dlam[i_opt]),
            "omega_eta_opt_over_T": w_eta_opt / T,
            "eta_peak": eta_pk,
            "high_w_log_slope": float(slope_hi),
            "w_times_dlam_at_200T": float((w_curve[-1] / T) * dlam[-1]),
            "w_over_T": [float(x) for x in w_curve / T],
            "dlam_dg": [float(x) for x in dlam],
            "dlam_K_dg": [float(x) for x in dlam_K],
            "dlam_Z_dg": [float(x) for x in dlam_Z],
            "dP0_dg": [float(x) for x in dP0],
            "eta": [float(x) for x in eta],
        }

    assert br_curves["-1.00"]["omega_eta_opt_over_T"] < br_curves["-0.85"]["omega_eta_opt_over_T"] < br_curves["-0.70"]["omega_eta_opt_over_T"], (
        "Expected refined omega_eta_opt/T_c to shift upward as |gamma_d| decreases"
    )

    # 3. Verify dependence of omega_0/T and omega_opt/T on base frequency wb/T
    base_scan = []
    for wb_r in [2.0, 4.0, 6.0, 10.0, 15.0]:
        wb_v = wb_r * T
        for gd in [-1.0, -0.85, -0.75]:
            l_hi = solve_fs(gd, [(1000.0, wb_v)], T, N_main)[0]
            if l_hi <= 1.0:
                base_scan.append({"wb_over_T": wb_r, "gamma_d": gd, "reachable": False, "lam_1000": l_hi})
                continue
            g2c = float(brentq(lambda g: solve_fs(gd, [(g, wb_v)], T, N_main)[0] - 1.0, 0.01, 500.0))
            wg = np.logspace(-1.5, 2.0, 160) * T
            lam0_b, _, Z_b, psi_b, dlam, _, _, dP0 = br_derivative(gd, [(g2c, wb_v)], T, wg, N_main)
            w0_r = None
            if gd > -1.0:
                idx = np.where(dlam[:-1] * dlam[1:] < 0)[0]
                if len(idx) > 0:
                    ic = int(idx[0])
                    w0_r = float(brentq(
                        lambda w: float(br_derivative(gd, [(g2c, wb_v)], T, np.array([w]), N_main)[4][0]),
                        float(wg[ic]), float(wg[ic + 1])
                    )) / T
            io = int(np.argmax(dlam))
            eta_b = dlam / (-dP0)
            ie = int(np.argmax(eta_b))
            if 0 < ie < len(wg) - 1:
                ns_b = np.arange(N_main)
                wn_b = (2 * ns_b + 1) * np.pi * T
                nu_b = 2 * np.pi * T * np.arange(2 * N_main + 1)
                idx_db = np.abs(ns_b[:, None] - ns_b[None, :])
                idx_sb = ns_b[:, None] + ns_b[None, :] + 1
                wpsi_b = psi_b / np.sqrt(wn_b * Z_b)
                psi2_Z_b = (psi_b**2) / Z_b

                def _eta_b(wp: float) -> float:
                    dl = 2.0 * wp / (nu_b**2 + wp**2)
                    dcs = np.empty(N_main)
                    dcs[0] = dl[0]
                    dcs[1:] = dl[0] + 2.0 * np.cumsum(dl[1:N_main])
                    dZ = (np.pi * T / wn_b) * dcs
                    dp0 = -2.0 * np.pi * T * np.sum(dZ / (wn_b * Z_b**2))
                    dK = (-gd) * (dl[idx_db] + dl[idx_sb])
                    dlm = float(np.pi * T * (wpsi_b @ (dK @ wpsi_b))) - lam0_b * float(np.sum(psi2_Z_b * dZ))
                    return float(dlm / (-dp0))

                res_eb = minimize_scalar(
                    lambda wp: -_eta_b(float(wp)),
                    bounds=(float(wg[ie - 1]), float(wg[ie + 1])),
                    method="bounded",
                    options={"xatol": 1e-11},
                )
                w_eta_b = float(res_eb.x)
                eta_pk_b = _eta_b(w_eta_b)
            else:
                w_eta_b = float(wg[ie])
                eta_pk_b = float(eta_b[ie])
            base_scan.append({
                "wb_over_T": wb_r,
                "gamma_d": gd,
                "reachable": True,
                "g2c": g2c,
                "omega_0_over_T": w0_r,
                "omega_opt_over_T": float(wg[io] / T),
                "omega_eta_opt_over_T": w_eta_b / T,
                "eta_peak": eta_pk_b,
            })

    # 4. Fixed-(wb/T) strong-coupling ceiling Lambda_inf(wb/T) and reachability bound
    #    |gamma_d| >= 1/Lambda_inf(wb/T) required for Tc/wb >= T/wb (NOT Tc > 0!).
    #    As wb/T -> inf, Lambda_inf(wb/T) grows logarithmically (~ ln(2 e^gamma wb / (pi T))).
    euler_gamma = 0.5772156649015329
    ceiling_rows = []
    for wb_r in [1.0, 2.0, 4.0, 6.0, 10.0, 15.0, 25.0, 50.0, 100.0]:
        wb_v = wb_r * T
        N_sc = 500 if wb_r <= 25.0 else max(500, int(round(6.0 * wb_r)))
        l10 = solve_fs(-1.0, [(10.0, wb_v)], T, N_sc)[0]
        l100 = solve_fs(-1.0, [(100.0, wb_v)], T, N_sc)[0]
        l1000 = solve_fs(-1.0, [(1000.0, wb_v)], T, N_sc)[0]
        l10000 = solve_fs(-1.0, [(10000.0, wb_v)], T, N_sc)[0]
        l_inf = solve_fs_strong_coupling_inf(-1.0, wb_v, T, N_sc)
        assert l10 < l100 < l1000 < l10000 < l_inf, f"Monotonicity failed at wb/T={wb_r}"
        # Verify exact linearity in -gamma_d
        l_g85 = solve_fs(-0.85, [(1000.0, wb_v)], T, N_sc)[0]
        assert abs(l_g85 - 0.85 * l1000) < 1e-13
        ceiling_rows.append({
            "wb_over_T": wb_r,
            "N_sc": N_sc,
            "Lambda_g10": l10,
            "Lambda_g100": l100,
            "Lambda_g1000": l1000,
            "Lambda_g10000": l10000,
            "Lambda_inf": l_inf,
            "gamma_d_abs_min_at_10000": 1.0 / l10000,
            "gamma_d_abs_min_inf": 1.0 / l_inf,
            "log_asymp_2egamma_wb_over_piT": float(np.log(2.0 * np.exp(euler_gamma) * wb_r / np.pi)),
        })
    for r_prev, r_next in zip(ceiling_rows[:-1], ceiling_rows[1:]):
        assert r_next["Lambda_inf"] > r_prev["Lambda_inf"], "Lambda_inf must increase with wb/T"
    assert ceiling_rows[-1]["Lambda_inf"] > ceiling_rows[3]["Lambda_inf"] + 2.0

    # Explicit verification that |gamma_d| = 0.5 < 0.5635 still has finite Tc > 0!
    def _n_ce(t: float) -> int:
        return max(500, int(round(6.0 / t)))

    tc_gd05_g1 = float(brentq(lambda t: solve_fs(-0.5, [(1.0, 1.0)], t, _n_ce(t))[0] - 1.0, 0.015, 0.15, xtol=1e-12))
    tc_gd05_conv = {
        str(Nc): float(brentq(lambda t: solve_fs(-0.5, [(1.0, 1.0)], t, Nc)[0] - 1.0, 0.015, 0.15, xtol=1e-12))
        for Nc in [200, 400, 800]
    }
    tc_gd05_g10000 = float(brentq(lambda t: solve_fs(-0.5, [(10000.0, 1.0)], t, _n_ce(t))[0] - 1.0, 0.05, 0.25, xtol=1e-12))
    tc_gd05_inf = float(brentq(lambda t: solve_fs_strong_coupling_inf(-0.5, 1.0, t, _n_ce(t)) - 1.0, 0.05, 0.25, xtol=1e-12))
    gd_wb6_inf = -ceiling_rows[3]["gamma_d_abs_min_inf"]
    tc_check_wb6 = float(brentq(lambda t: solve_fs_strong_coupling_inf(gd_wb6_inf, 1.0, t, _n_ce(t)) - 1.0, 0.08, 0.30, xtol=1e-12))
    assert 0.04 < tc_gd05_g1 < 0.045, f"Unexpected Tc for gd=-0.5,g2=1,wb=1: {tc_gd05_g1}"
    assert tc_gd05_g1 < tc_gd05_g10000 < tc_gd05_inf
    assert abs(tc_check_wb6 - 1.0 / 6.0) < 1e-6, f"Expected Tc/wb=1/6 at gd={gd_wb6_inf}, got {tc_check_wb6}"
    counterexample_gd_m05 = {
        "gamma_d": -0.5,
        "g2": 1.0,
        "wb": 1.0,
        "Tc": tc_gd05_g1,
        "wb_over_Tc": 1.0 / tc_gd05_g1,
        "Tc_N_convergence": tc_gd05_conv,
        "Tc_at_g2_10000": tc_gd05_g10000,
        "Tc_at_g2_inf": tc_gd05_inf,
        "wb6_threshold_gamma_d": gd_wb6_inf,
        "wb6_threshold_Tc_over_wb_inf": tc_check_wb6,
    }

    # 5. Finite-difference cross-check of Hellmann-Feynman formula
    g2c_85 = br_curves["-0.85"]["g2c"]
    eps = 1e-7
    fd_checks = []
    for w_r in [0.2, 1.0, 2.5, 6.0, 20.0]:
        wp = w_r * T
        _, _, _, _, dlam_a, _, _, dP0_a = br_derivative(-0.85, [(g2c_85, wb)], T, np.array([wp]), N_main)
        lp, _, _, pp, _, _ = solve_fs(-0.85, [(g2c_85, wb), (eps, wp)], T, N_main)
        l0, _, _, p0, _, _ = solve_fs(-0.85, [(g2c_85, wb)], T, N_main)
        dlam_fd = (lp - l0) / eps
        dP0_fd = (pp - p0) / eps
        rel_l = abs(float(dlam_a[0]) - dlam_fd) / max(1e-6, abs(dlam_fd))
        rel_p = abs(float(dP0_a[0]) - dP0_fd) / abs(dP0_fd)
        assert rel_l < 1e-5 and rel_p < 1e-5
        fd_checks.append({"w_over_T": w_r, "dlam_rel_err": rel_l, "dP0_rel_err": rel_p})

    # 6. 80-dps Arb certification at N=80 (exact Tc on N=80 matrix)
    g2c_m1_80 = float(brentq(lambda g: solve_fs(-1.0, [(g, wb)], T, 80)[0] - 1.0, 0.05, 1.0))
    g2c_85_80 = float(brentq(lambda g: solve_fs(-0.85, [(g, wb)], T, 80)[0] - 1.0, 0.05, 1.5))
    arb_m1 = arb_verify_m0_and_low_w(-1.0, g2c_m1_80, wb, T, 80)
    arb_85 = arb_verify_m0_and_low_w(-0.85, g2c_85_80, wb, T, 80)
    assert arb_m1["residual_l2_upper"] < 1e-60, f"m1 res={arb_m1['residual_l2_upper']}"
    assert arb_85["residual_l2_upper"] < 1e-60, f"85 res={arb_85['residual_l2_upper']}"
    assert abs(arb_m1["c_m0_mid"]) < 1e-12, f"m1 c_m0={arb_m1['c_m0_mid']}"
    assert arb_85["c_m0_mid"] < -0.05, f"85 c_m0={arb_85['c_m0_mid']}"  # strictly negative pair-breaking residue (~ -0.08215)
    assert abs(arb_m1["low_w_linear_check"]["ratio_d2_over_d1"] - 2.0) < 1e-6, f"ratio={arb_m1['low_w_linear_check']}"

    out = {
        "theorem": "Theorem 1 — Exact linearized d-wave Eliashberg functional derivatives and fixed-(omega_b/T) strong-coupling ceiling",
        "parameters": {"T": T, "wb": wb, "wb_over_T": wb / T, "N_main": N_main},
        "sympy_proofs": sym,
        "convergence_N": conv_rows,
        "br_curves": br_curves,
        "base_frequency_scan": base_scan,
        "strong_coupling_ceiling": ceiling_rows,
        "strong_coupling_counterexample_gd_m05": counterexample_gd_m05,
        "hf_vs_fd_checks": fd_checks,
        "arb_80dps_certs": {"gamma_d_-1.0": arb_m1, "gamma_d_-0.85": arb_85},
    }
    out_path = Path(__file__).resolve().parent.parent / "data" / "results_t1.json"
    out_path.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(f"Wrote {out_path}")
    print(f"  gd=-1.00: g2c={br_curves['-1.00']['g2c']:.6f}, w_opt/T={br_curves['-1.00']['omega_opt_over_T']:.3f}, w_eta/T={br_curves['-1.00']['omega_eta_opt_over_T']:.4f}, hi_slope={br_curves['-1.00']['high_w_log_slope']:.4f}")
    print(f"  gd=-0.85: g2c={br_curves['-0.85']['g2c']:.6f}, w0/T={br_curves['-0.85']['omega_0_over_T']:.4f}, w_opt/T={br_curves['-0.85']['omega_opt_over_T']:.3f}, w_eta/T={br_curves['-0.85']['omega_eta_opt_over_T']:.4f}, hi_slope={br_curves['-0.85']['high_w_log_slope']:.4f}")
    print(f"  gd=-0.70: g2c={br_curves['-0.70']['g2c']:.6f}, w_eta/T={br_curves['-0.70']['omega_eta_opt_over_T']:.4f}, eta_peak={br_curves['-0.70']['eta_peak']:.6f}")
    print(f"  Arb residuals: m1={arb_m1['residual_l2_upper']:.2e}, 85={arb_85['residual_l2_upper']:.2e}, c_m0(-1)={arb_m1['c_m0_mid']:.2e}, c_m0(-0.85)={arb_85['c_m0_mid']:.6f}")
    print(f"  Fixed wb/T=6 ceiling: Lambda(g2=10000)={ceiling_rows[3]['Lambda_g10000']:.6f}, Lambda_inf={ceiling_rows[3]['Lambda_inf']:.6f}, |gamma_d|_min_inf={ceiling_rows[3]['gamma_d_abs_min_inf']:.6f} (bound on Tc/wb<=1/6, NOT Tc=0)")
    print(f"  Fixed wb/T=100 ceiling: Lambda_inf={ceiling_rows[-1]['Lambda_inf']:.6f}, |gamma_d|_min_inf={ceiling_rows[-1]['gamma_d_abs_min_inf']:.6f}")
    print(f"  Counterexample gd=-0.5, g2=1, wb=1: Tc={tc_gd05_g1:.6f} (wb/Tc={1.0/tc_gd05_g1:.2f}), Tc(g2=inf)={tc_gd05_inf:.6f}")


if __name__ == "__main__":
    main()
