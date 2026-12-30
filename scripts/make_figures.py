#!/usr/bin/env python3
"""Generate publication-quality figures for PC-2032 (PNG, inspected visually)."""

from __future__ import annotations

import json
import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
from guard import enforce_runtime_guard

enforce_runtime_guard()

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
FIG_DIR = ROOT / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)


def main() -> None:
    t1 = json.loads((ROOT / "data" / "results_t1.json").read_text())
    t2 = json.loads((ROOT / "data" / "results_t2.json").read_text())
    t3 = json.loads((ROOT / "data" / "results_t3.json").read_text())
    t4 = json.loads((ROOT / "data" / "results_t4.json").read_text())

    plt.rcParams.update({"font.size": 9.5, "axes.grid": True, "grid.alpha": 0.25, "figure.dpi": 150})

    # Fig 1: Bergmann-Rainer functional derivatives & efficiency eta = dlam/(-dP0)
    fig, axes = plt.subplots(1, 2, figsize=(10.2, 4.0))
    for gd_key, label, col, ls in [
        ("-1.00", r"$\gamma_d = -1.00$ (Anderson cancel.)", "#1b6ca8", "-"),
        ("-0.85", r"$\gamma_d = -0.85$ (pair-breaking $< \omega_0$)", "#c83e37", "--"),
        ("-0.75", r"$\gamma_d = -0.75$", "#2a8c55", "-."),
    ]:
        c = t1["br_curves"].get(gd_key, {})
        if not c.get("reachable"):
            continue
        w = np.array(c["w_over_T"])
        axes[0].semilogx(w, c["dlam_dg"], color=col, ls=ls, lw=2.0, label=label)
        axes[1].semilogx(w, c["eta"], color=col, ls=ls, lw=2.0, label=label)
    axes[0].axhline(0.0, color="k", lw=0.8)
    axes[0].set_xlim(0.08, 200)
    axes[0].set_ylim(-5.0, 2.3)
    axes[0].set_xlabel(r"Probe frequency $\omega / T_c$")
    axes[0].set_ylabel(r"$\delta \lambda_d / \delta g(\omega)$")
    axes[0].set_title(r"(a) Exact $d$-wave Bergmann-Rainer derivative ($\lambda_d = 1$)")
    axes[0].legend(fontsize=8, loc="lower right")

    axes[1].axhline(0.0, color="k", lw=0.8)
    axes[1].set_xlim(0.08, 200)
    axes[1].set_xlabel(r"Probe frequency $\omega / T_c$")
    axes[1].set_ylabel(r"$\eta(\omega) = (\delta\lambda_d/\delta g)/(-\delta P_{0,d}/\delta g)$")
    axes[1].set_title(r"(b) Marginal pairing gain per unit $P_{0,d}$ suppression")
    axes[1].legend(fontsize=8, loc="lower right")
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig1_br_derivatives.png", bbox_inches="tight")
    plt.close(fig)

    # Fig 2: Convex-hull chord gain (fixed area, equal_time, static, fsum) & finite 3-pole Tc boost
    fig, axes = plt.subplots(1, 2, figsize=(10.2, 4.0))
    h85 = t2["convex_hull_curves"]["gamma_d_-0.85"]["modes"]["area"]
    axes[0].plot(h85["x"], h85["y"], "#1b6ca8", lw=2.0, label=r"Curve $(-\delta P_{0,d}/\delta g,\, \delta\lambda_d/\delta g)$")
    xt = h85["x_triple"]
    yt = h85["y_triple"]
    axes[0].plot([xt[0], xt[2]], [yt[0], yt[2]], "r--", lw=1.6, label=r"2-pole chord ($\omega_1, \omega_3$)")
    axes[0].scatter(xt, yt, color=["#c83e37", "#2a8c55", "#c83e37"], s=55, zorder=5)
    wt = h85["w_triple_over_T"]
    axes[0].annotate(rf"$\omega_1={wt[0]:.0f}T$", (xt[0], yt[0]), xytext=(0, -16), ha="center", textcoords="offset points", fontsize=8)
    axes[0].annotate(rf"$\omega_2={wt[1]:.0f}T$", (xt[1], yt[1]), xytext=(8, 7), textcoords="offset points", fontsize=8, color="#2a8c55")
    axes[0].annotate(rf"$\omega_3={wt[2]:.0f}T$", (xt[2], yt[2]), xytext=(-4, -15), ha="center", textcoords="offset points", fontsize=8)
    axes[0].set_xlim(0, max(xt[0] * 1.18, 16))
    axes[0].set_ylim(-3.2, 2.3)
    axes[0].axhline(0.0, color="k", lw=0.7)
    axes[0].set_xlabel(r"$-\delta P_{0,d}(T)/\delta g$ (fixed area)")
    axes[0].set_ylabel(r"$\delta \lambda_d / \delta g$")
    axes[0].set_title(r"(a) Concavity: 2-pole $\to$ 1-pole pinch (fixed $I_{\mathrm{area}}, P_{0,d}$)")
    axes[0].legend(fontsize=8, loc="lower left")

    modes = ["area", "equal_time", "static", "fsum"]
    labels = ["area", "equal-time", "static", "f-sum"]
    ratios = [t2["finite_3pole_demos"][m]["Tc2_over_Tc1"] for m in modes]
    bars = axes[1].bar(labels, ratios, color=["#1b6ca8", "#2a8c55", "#d9822b", "#6f42c1"], width=0.55)
    axes[1].axhline(1.0, color="k", lw=0.9, ls="--")
    for b, r, m in zip(bars, ratios, modes):
        rd = t2["finite_3pole_demos"][m]["redistribution"]
        fa_dn = rd["frac_down_area"] * 100.0
        fi_dn = rd["frac_down_Iw"] * 100.0
        txt = f"{r:.2f}x\n{fa_dn:.0f}%↓ area" if m == "area" else f"{r:.2f}x\n{fa_dn:.0f}%↓ area\n{fi_dn:.0f}%↓ $I_w$"
        axes[1].text(b.get_x() + b.get_width() / 2.0, r + 0.08, txt, ha="center", va="bottom", fontsize=7.6)
    axes[1].set_ylim(0.9, max(ratios) * 1.32)
    axes[1].set_ylabel(r"$T_{c,2} / T_{c,1}$ (exact $P_{0,d}(T_*)$ & sum-rule match)")
    axes[1].set_title(r"(b) Two-sided pinch $T_c$ boost (not low$\to$high; $\gamma_d=-0.85$)")
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_convex_hull_nogo.png", bbox_inches="tight")
    plt.close(fig)

    # Fig 3: Finite-bandwidth static-susceptibility P0(w) crossing and lambda_d(T) curves
    fig, axes = plt.subplots(1, 2, figsize=(10.2, 4.0))
    sc = t3["omega_scan_T_star"]
    ds = t3["single_mode_demos"]["-0.85"]
    ax1 = axes[0]
    ax2 = ax1.twinx()
    ax1.semilogx(sc["omega"], sc["P0"], "#1b6ca8", lw=2.0, label=r"$P_{0,d}(T_*)$ (left)")
    ax2.semilogx(sc["omega"], sc["lam_d"], "#c83e37", ls="--", lw=2.0, label=r"$\lambda_d(T_*)$ (right)")
    ax1.axhline(ds["P0_1"], color="#1b6ca8", lw=0.9, ls=":")
    ax1.scatter([ds["w1"], ds["w2"]], [ds["P0_1"], ds["P0_2"]], color="#1b6ca8", s=50, zorder=5)
    ax2.scatter([ds["w1"], ds["w2"]], [ds["lam_d_1_at_T_star"], ds["lam_d_2_at_T_star"]], color="#c83e37", s=50, zorder=5)
    ax2.axhline(1.0, color="k", lw=0.8, ls=":")
    ax1.set_xlabel(r"Mode frequency $\omega / t$ (fixed $\chi'(0)=0.50$, $D=4t$)")
    ax1.set_ylabel(r"Dressed pair bubble $P_{0,d}(T_*)$", color="#1b6ca8")
    ax2.set_ylabel(r"$d$-wave eigenvalue $\lambda_d(T_*)$", color="#c83e37")
    ax1.set_title(r"(a) Exact $P_{0,d}(T_*)$ crossing ($\omega_1=0.5 \to \omega_2=%.2f$)" % ds["w2"])
    lines = ax1.get_lines()[:1] + ax2.get_lines()[:1]
    ax1.legend(lines, [l.get_label() for l in lines], fontsize=8, loc="upper left")

    c1 = t3["temperature_curves"]["system_1"]
    c2 = t3["temperature_curves"]["system_2"]
    axes[1].plot([r["T"] for r in c1], [r["lam_d"] for r in c1], "#1b6ca8", lw=2.0, label=rf"$\omega_1={ds['w1']:.2f}t$ ($T_c={ds['Tc1']:.4f}t$)")
    axes[1].plot([r["T"] for r in c2], [r["lam_d"] for r in c2], "#c83e37", lw=2.0, label=rf"$\omega_2={ds['w2']:.2f}t$ ($T_c={ds['Tc2']:.4f}t$)")
    axes[1].axhline(1.0, color="k", lw=0.9, ls="--")
    axes[1].axvline(ds["T_star"], color="#2a8c55", lw=1.0, ls=":", label=rf"$T_*={ds['T_star']:.2f}t > T_{{c,2}}$")
    axes[1].set_xlabel(r"Temperature $T / t$")
    axes[1].set_ylabel(r"$d$-wave eigenvalue $\lambda_d(T)$")
    axes[1].set_title(rf"(b) Nonlinear $T_c$ shift: $T_{{c,2}}/T_{{c,1}} = {ds['Tc2_over_Tc1']:.2f}\times$")
    axes[1].legend(fontsize=8, loc="upper right")
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig3_finite_bw_crossing.png", bbox_inches="tight")
    plt.close(fig)

    # Fig 4: Full 2D square-lattice Eliashberg P0 crossing & functional derivative along (q, q)
    fig, axes = plt.subplots(1, 2, figsize=(10.2, 4.0))
    os2 = t4["omega_scan_Ts"]
    sm = t4["static_matched_shift"]
    ax1 = axes[0]
    ax2 = ax1.twinx()
    ax1.semilogx([r["w"] for r in os2], [r["P0_tail"] for r in os2], "#1b6ca8", lw=2.0, label=r"$P_{0,d}(T_*)$ (left)")
    ax2.semilogx([r["w"] for r in os2], [r["lam_d"] for r in os2], "#c83e37", ls="--", lw=2.0, label=r"$\lambda_d(T_*)$ (right)")
    ax1.axhline(sm["P0_tail_1"], color="#1b6ca8", lw=0.9, ls=":")
    ax1.scatter([sm["w1"], sm["w2"]], [sm["P0_tail_1"], sm["P0_tail_2"]], color="#1b6ca8", s=50, zorder=5)
    ax2.scatter([sm["w1"], sm["w2"]], [sm["lam1_Ts"], sm["lam2_Ts"]], color="#c83e37", s=50, zorder=5)
    ax2.axhline(1.0, color="k", lw=0.8, ls=":")
    ax1.set_xlabel(r"Mode frequency $\omega / t$ (2D lattice, $t'=-0.3t$, $n=0.85$)")
    ax1.set_ylabel(r"Dressed pair bubble $P_{0,d}(T_*)$", color="#1b6ca8")
    ax2.set_ylabel(r"2D $d$-wave eigenvalue $\lambda_d(T_*)$", color="#c83e37")
    ax1.set_title(rf"(a) 2D crossing ($\lambda_d$: {sm['lam1_Ts']:.2f}$\to${sm['lam2_Ts']:.2f}, $N_k=32$)")
    lines = ax1.get_lines()[:1] + ax2.get_lines()[:1]
    ax1.legend(lines, [l.get_label() for l in lines], fontsize=8, loc="upper left")

    fd = t4["fd_map_qq"]
    for qf, col, ls in [(1.0, "#1b6ca8", "-"), (0.875, "#2a8c55", "--"), (0.75, "#d9822b", "-."), (0.625, "#c83e37", ":")]:
        pts = sorted([r for r in fd if abs(r["q_over_pi"] - qf) < 1e-6], key=lambda x: x["w_over_T"])
        axes[1].semilogx([p["w_over_T"] for p in pts], [p["dlam_dchi"] for p in pts], color=col, ls=ls, marker="o", ms=3.5, lw=1.8, label=rf"$q = {qf:.3g}\pi$")
    axes[1].axhline(0.0, color="k", lw=0.8)
    axes[1].set_xlabel(r"Probe frequency $\omega / T_*$")
    axes[1].set_ylabel(r"$\delta \lambda_d / \delta \chi''(\mathbf{q}, \omega)$ (star-avg)")
    axes[1].set_title(r"(b) 2D SC $\delta\lambda_d/\delta\chi''$ ($\lambda_d=0.322$, $\mathbf{q}=(q,q)$)")
    axes[1].legend(fontsize=8, loc="upper right")
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig4_lattice2d_eliashberg.png", bbox_inches="tight")
    plt.close(fig)
    print("Generated 4 figures in", FIG_DIR)


if __name__ == "__main__":
    main()
