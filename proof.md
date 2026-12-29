# PC-2032: Spectral-Weight Redistribution Bounds, Finite-Bandwidth Crossing, and 2D Square-Lattice Linearized Eliashberg Results

**Problem:** [PC-2032 — Can shifting normal-state magnetic spectral weight raise the d-wave transition temperature?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2032)  
**Scope:** Strictly a **partial result** on `PC-2032`. Accepted community submission [#3849](https://github.com/OpenRSI-Foundation/physics-commons/issues/3849) (2026-12-21) already answers existence affirmatively within a 32-momentum patch reduced grand-canonical model with infinite-range collective pair coupling and auxiliary Ising variables ($0.0251 g^2 < \Delta T_c < 0.0255 g^2$ for $0 < g \le 10^{-12}$, $T_* \in (1.005, 1.020)$). Here we address the still-open **continuum / Eliashberg / 2D square-lattice cuprate-like** problem (with **zero** auxiliary Ising variables, **strictly fixed** momentum structure $\gamma_d$ or $\hat{f}(\mathbf{q})$, and **strictly matched** dressed intrinsic $d$-wave pairfield susceptibility $P_{0,d}(T_*)$ at $T_* > \max(T_{c,1}, T_{c,2})$), delivering both exact **no-go** constraints and constructive **go** demonstrations. Applicability to a specific chemical substitution in real cuprate materials remains strictly open.

---

## Relation to Prior Work

- **Scalapino, Loh, and Hirsch**, *Phys. Rev. B* **34**, 8190–8192 (1986), DOI `10.1103/PhysRevB.34.8190`: establishes the momentum-transfer sign mechanism for spin-fluctuation-mediated $d$-wave pairing (the reason earlier submission [#3087](https://github.com/OpenRSI-Foundation/physics-commons/issues/3087) was declined on 2026-12-18). Every shift in this work holds momentum structure **strictly fixed** ($\gamma_d$ in Theorems 1–3, $\hat{f}(\mathbf{q})$ in Theorem 4).
- **Millis, Sachdev, and Varma**, *Phys. Rev. B* **37**, 4975–4986 (1988), DOI `10.1103/PhysRevB.37.4975`: low-frequency magnetic pair breaking in anisotropic superconductors.
- **Monthoux and Scalapino**, *Phys. Rev. B* **50**, 10339–10341 (1994), DOI `10.1103/PhysRevB.50.10339`: 2D Hubbard FLEX variation of $T_c$ with spin-fluctuation spectral weight, finding an optimal frequency $\sim 10 T_c$.
- **Scalapino**, *Rev. Mod. Phys.* **84**, 1383–1417 (2012), [`arXiv:1207.4093`](https://arxiv.org/abs/1207.4093): defines the intrinsic pairfield susceptibility (Eq. (17)) and poses the normal-state spectral-weight shift remark (p. 47).
- **Dahm and Scalapino**, *Phys. Rev. B* **97**, 184504 (2018), [`arXiv:1802.08007`](https://arxiv.org/abs/1802.08007): numerical functional derivative $\delta\lambda_d/\delta\chi''(\mathbf{q}, \omega)$ for $\mathrm{YBCO}_{6.6}$ ($T_c = 61\text{ K}$, $T = 70\text{ K}$), finding pair breaking below $\sim 25\text{ meV}$ and high-frequency scaling $\sim -\cos(q)/\omega$.
- **Li et al.**, [`arXiv:1806.10633`](https://arxiv.org/abs/1806.10633) (2018): LSCO normal-state magnetic peak at $\sim 20\text{ meV}$.
- **Yamase**, [`arXiv:2309.00679`](https://arxiv.org/abs/2309.00679) (2023): small-$\mathbf{q}$ "self-restraint" suppression of spin-fluctuation $d$-wave pairing.
- **Bergmann and Rainer**, *Z. Phys.* **263**, 59–68 (1973), Crossref DOI `10.1007/bf02351862`: phonon Eliashberg functional derivative (see Audit `AUD-01` below for the Ref. [5] discrepancy in `arXiv:1802.08007v1`).

---

## Theorem 1 — Exact Linearized $d$-Wave Eliashberg Functional Derivatives and Strong-Coupling Ceiling

**Source:** `scripts/prove_theorem_1.py`, `data/results_t1.json`.

Consider the Fermi-surface-projected linearized $d$-wave Eliashberg system with fixed momentum-transfer projection $\gamma_d = \langle d_{\mathbf{k}} d_{\mathbf{k}+\mathbf{q}}\rangle_{\mathrm{FS}} / \langle d_{\mathbf{k}}^2\rangle_{\mathrm{FS}} \in [-1, 1]$ and bosonic spectral density $B(\omega)/\pi = \sum_j g_j^2 \delta(\omega - \omega_j)$ giving $D(\nu_m) = \sum_j g_j^2 \frac{2\omega_j}{\nu_m^2 + \omega_j^2}$ ($\omega_n = (2n+1)\pi T$, $\nu_m = 2\pi T m$):

$$\lambda_d \tilde{\Delta}_n = \pi T \sum_{n' \ge 0} (-\gamma_d)\left[\lambda(|n-n'|) + \lambda(n+n'+1)\right] \frac{\tilde{\Delta}_{n'}}{\omega_{n'} Z_{n'}}, \qquad Z_n = 1 + \frac{\pi T}{\omega_n}\left[\lambda(0) + 2\sum_{m=1}^{n}\lambda(m)\right].$$

1. **Exact odd-frequency telescoping and $m=0$ dichotomy (SymPy + 80-dps Arb):** SymPy verifies exact algebraic telescoping of the folded self-energy sum $\sum_{n'=-\infty}^{\infty} \lambda(|n-n'|)\operatorname{sgn}(2n'+1) = \lambda(0) + 2\sum_{m=1}^n \lambda(m)$ (boundary indices verified strictly $\ge M - n$ for $n = 0,\dots,4$). Applying the Hellmann–Feynman theorem to the symmetrized matrix $A_{nn'} = \pi T (-\gamma_d)[\lambda(|n-n'|)+\lambda(n+n'+1)] / \sqrt{\omega_n Z_n \omega_{n'} Z_{n'}}$ yields the exact $m=0$ static-mode residue:
   $$c_{m=0} \equiv \lim_{\omega\to 0^+} \omega\,\frac{\delta\lambda_d}{\delta g(\omega)} = -2\pi T (\gamma_d + \lambda_d) \sum_{n\ge 0} \frac{\psi_n^2}{\omega_n Z_n}.$$
   - At $\gamma_d = -1, \lambda_d = 1$: exact Anderson-like cancellation $c_{m=0} \equiv 0$, so $\delta\lambda_d/\delta g(\omega) \propto +\omega > 0$ for all $\omega > 0$ (verified in 80-dps Arb at $N=80$: `eig_arb_mid = 1.000000000000005`, residual $\le 2.49\times 10^{-64}$, `c_m0 = -3.74e-15` limited only by float64 `g2c`, ratio $d(2\times 10^{-5}T)/d(10^{-5}T) = 1.999999999986$).
   - For every $|\gamma_d| < 1$ at $\lambda_d = 1$: $c_{m=0} < 0$, forcing $\delta\lambda_d/\delta g(\omega) \sim c_{m=0}/\omega \to -\infty$ as $\omega \to 0^+$ and a unique zero crossing $\omega_0(\gamma_d, T_c)$! At $\gamma_d = -0.85, \omega_b/T_c = 6, N=80$: 80-dps Arb residual $\le 7.07\times 10^{-65}$ and `c_m0 = -0.082154`.
2. **Convergence & atlas ($T = 0.05, \omega_b/T = 6$):** Matsubara convergence across $N \in \{100, 200, 400, 800\}$ converges `g2c = 0.3409722195`, `omega_0/T = 2.2547173155`, and `dlam_peak = 1.0662248174` to 9+ digits. Across $\gamma_d$:

| $\gamma_d$ | $g_c^2$ | $\omega_0 / T_c$ | $\omega_{\mathrm{opt}} / T_c$ | Peak $\delta\lambda_d/\delta g$ | $\omega_{\eta,\mathrm{opt}}/T_c$ | Peak $\eta = \frac{\delta\lambda_d}{-\delta P_{0,d}}$ | High-$\omega$ log slope ($60$–$200\,T$) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $-1.00$ | 0.221093 | none | 7.475 | 1.9597 | 18.974 | 0.5260 | $-0.9476$ |
| $-0.95$ | 0.250538 | 1.185 | 8.000 | 1.6395 | 18.974 | 0.4943 | $-0.9446$ |
| $-0.90$ | 0.288916 | 1.752 | 8.581 | 1.3413 | 18.974 | 0.4625 | $-0.9409$ |
| $-0.85$ | 0.340972 | 2.255 | 9.241 | 1.0662 | 18.974 | 0.4305 | $-0.9362$ |
| $-0.80$ | 0.415509 | 2.750 | 10.010 | 0.8155 | 18.974 | 0.3983 | $-0.9302$ |
| $-0.75$ | 0.530862 | 3.268 | 10.935 | 0.5903 | 18.974 | 0.3658 | $-0.9221$ |
| $-0.70$ | 0.732495 | 3.837 | 12.089 | 0.3929 | 18.974 | 0.3333 | $-0.9105$ |

   Note that $\omega_{\mathrm{opt}}/T_c = 7.475$ at $\gamma_d = -1.00$ matches classic Bergmann–Rainer ($\sim 7\,T_c$), while $\omega_{\mathrm{opt}}/T_c = 9.24\text{–}10.01$ at $\gamma_d \in [-0.85, -0.80]$ matches Monthoux & Scalapino (1994, $\sim 10\,T_c$). Notice also that the marginal efficiency $\eta(\omega) = (\delta\lambda_d/\delta g)/(-\delta P_{0,d}/\delta g)$ peaks at $\omega/T_c \approx 18.97$ for **every** $\gamma_d$ (independent of $\gamma_d$, since $\delta\lambda_d$ scales linearly with $-\gamma_d$ while $\delta P_{0,d}$ is independent of $\gamma_d$).
3. **Strong-coupling ceiling:** Because $Z_n$ is independent of $\gamma_d$, $\lambda_d(\gamma_d) = (-\gamma_d)\Lambda(g^2, \omega_b/T)$. At $\omega_b/T = 6$, $\Lambda(g^2=10000) = 1.774678$, giving a sharp threshold $|\gamma_d^*| \ge 0.563482$ below which $T_c = 0$ at **any** coupling strength.
4. **Finite-difference check:** Hellmann–Feynman vs direct $\epsilon = 10^{-7}$ perturbation agrees to $3.4\times 10^{-8}\text{–}5.6\times 10^{-6}$ across $\omega/T \in [0.2, 20.0]$.

![Exact d-wave Bergmann-Rainer derivatives and pairing efficiency](figures/fig1_br_derivatives.png)

---

## Theorem 2 — Monotonicity No-Go and Three-Pole Convex-Hull Global Optimum (Infinite-Bandwidth FS-Projected Eliashberg)

**Source:** `scripts/prove_theorem_2.py`, `data/results_t2.json`.

We evaluate all four physical spectral sum rules for $B(\omega)/\pi = \sum_j g_j^2 \delta(\omega - \omega_j)$: `area` ($w(\omega)=1$), `equal_time` ($w(\omega)=\coth(\beta\omega/2)$), `static` ($w(\omega)=2/\omega$), and `fsum` ($w(\omega)=\omega$).

1. **Part 2a — Exact monotonicity NO-GO for strictly upward shifts:**
   - **UV finiteness:** SymPy verifies $\frac{1}{\omega_n Z_n^{(2)}} - \frac{1}{\omega_n Z_n^{(1)}} = -\frac{Z_n^{(2)} - Z_n^{(1)}}{\omega_n Z_n^{(1)} Z_n^{(2)}} = O(1/\omega_n^2)$–$O(1/\omega_n^3)$, so $\Delta P_{0,d}(T_*)$ is strictly UV-convergent.
   - **Static sum rule exact proof:** Every $m \ge 1$ mode enters $-\delta P_{0,d}/\delta\chi'(0)$ through $\frac{\omega^2}{\nu_m^2 + \omega^2}$, whose derivative is $\frac{2\omega\nu_m^2}{(\nu_m^2 + \omega^2)^2} > 0$ strictly for all $\omega > 0$, independent of $T$, $Z_n$, or cutoff $N_c$.
   - **80-dps Arb & dressed-$Z_n$ verification:** Across $u = \omega/(2\pi T) \in [10^{-2}, 10^2]$ in 80-dps Arb (bare $Z=1$, zero-free derivative intervals) and across strong dressed backgrounds ($g^2=0.22, \omega_b=0.3$; $g^2=1.0, \omega_b=0.05$; $g^2=3.0, \omega_b=0.05$; $N=500$), $(\delta P_{0,d}/\delta g)/w(\omega)$ is **strictly increasing** for `area`, `equal_time`, and `fsum`, and **strictly decreasing** for `static`. By Abel summation / integration by parts, **no first-order stochastically dominant (purely upward) spectral-weight shift** at fixed $\gamma_d$ can simultaneously conserve both $P_{0,d}(T_*)$ and **any** of the four sum rules in the particle-hole-symmetric infinite-bandwidth FS-projected Eliashberg model.
2. **Part 2b — Exact GO via three-pole redistributive shifts at strictly fixed $(I_w, P_{0,d}(T_*), \gamma_d)$:** In the $(x_w, y_w) = (-\delta P_{0,d}/w, \delta\lambda_d/w)$ plane, the curve is strictly concave for all four sum rules, so Carathéodory's theorem places the constrained optimum at intermediate frequency $\omega_2$. Moving weight simultaneously from low ($\omega_1 = 0.05$) and high ($\omega_3 = 2.20$) poles into $\omega_2 = 0.45$ ($g_2^2 = 0.40$, $\gamma_d = -0.85$, $T_* = 0.08 > T_{c,2} = 0.062968$, $W_c = 40$) gives huge nonlinear $T_c$ increases with **exact** $P_{0,d}(T_*)$ and sum-rule conservation:

| Fixed Sum Rule $I_w$ | $g_1^2$ ($\omega_1=0.05$) | $g_3^2$ ($\omega_3=2.20$) | $\lambda_d(T_*)$ ($1\to 2$) | $|P_{0,d}^{(1)} - P_{0,d}^{(2)}|$ | $T_{c,1}$ | $T_{c,2}$ | $T_{c,2}/T_{c,1}$ |
|---|---:|---:|---|---:|---:|---:|---:|
| `area` | 0.041837 | 0.358163 | $0.7481 \to 0.8875$ | $4.44\times 10^{-16}$ | 0.017962 | 0.062968 | **3.5055x** |
| `equal_time` | 0.051824 | 0.231697 | $0.6885 \to 0.8875$ | $4.44\times 10^{-16}$ | 0.012248 | 0.062968 | **5.1410x** |
| `static` | 0.033789 | 0.468843 | $0.8143 \to 0.8875$ | $8.88\times 10^{-16}$ | 0.029302 | 0.062968 | **2.1490x** |
| `fsum` | 0.064946 | 0.080342 | $0.6463 \to 0.8875$ | $2.22\times 10^{-14}$ | 0.009999 | 0.062968 | **6.2974x** |

   *UV cutoff check note:* In `solve_fs_fixed_cutoff`, `N = max(80, round(Wc/(2*pi*T)))` clamped `Wc=20` and `Wc=40` at `T_*=0.08` to the same `N=80` (`Delta_P0 = 0`), whereas doubling `Wc` to `80` (`N=159`) shifts `Delta_P0` by only `0.00318` (`area`), `-0.000146` (`equal_time`), `0.006146` (`static`), `-0.004027` (`fsum`), while $T_{c,2}/T_{c,1}$ stays identical to 4 significant digits (`3.5055x`, `5.1410x`, `2.1490x`, `6.2974x`).
3. **Literal `PC-2032` strictly upward shift (matching $P_{0,d}(T_*)$ only, no external sum-rule constraint):** Shifting a single pole from $\omega_1 = 0.06$ ($g_1^2 = 0.05$) to $\omega_2 = 0.80$ ($g_2^2 = 0.357515$) at $\gamma_d = -0.85, T_* = 0.08$ matches $P_{0,d}(T_*)$ exactly while increasing $T_c$ from `0.007976` to `0.054465` (**`6.8288x`**; $\lambda_d(T_*): 0.5389 \to 0.8522 < 1$). Moment ratios $(2)/(1)$ are reported transparently: `area = 7.1503x`, `equal_time = 2.5626x`, `static = 0.5363x`, `fsum = 95.3373x`.

![Convex-hull concavity and finite 3-pole Tc boost](figures/fig2_convex_hull_nogo.png)

---

## Theorem 3 — Finite-Bandwidth Static-Susceptibility Crossing and Strictly Upward $T_c$ Boost

**Source:** `scripts/prove_theorem_3.py`, `data/results_t3.json`.

For a flat electronic density of states on $[-D, D]$ ($D = 4t$), the exact Green's function integral gives $P_0(u) = \frac{1}{Du}\arctan(D/u)$ (SymPy-verified UV decay $2D/u^2$, making $P_{0,d}(T_*)$ itself UV-convergent!).

1. **80-dps Arb non-monotonicity certificate for `static` ($\chi'(0) = \text{const}$):** While `area`, `equal_time`, and `fsum` remain strictly monotonic at $D/T = 80$ and $266.7$, `static` becomes **strictly non-monotonic**! At $D=4, T=0.05, N=128$, 80-dps Arb certifies:
   $$\left.\frac{\delta P_{0,d}}{\delta\chi'(0)}\right|_{\omega=0.1} = -1.19263, \qquad \left.\frac{\delta P_{0,d}}{\delta\chi'(0)}\right|_{\omega=0.8} = -1.46432, \qquad \left.\frac{\delta P_{0,d}}{\delta\chi'(0)}\right|_{\omega=8.0} = -0.80654,$$
   with strict interval lower bounds $v(0.1) - v(0.8) \ge +0.27169$ and $v(8.0) - v(0.8) \ge +0.65778$.
2. **Self-consistent strictly upward shifts inside $[-D, D]$ with $T_* > \max(T_{c,1}, T_{c,2})$:**

| Model ($\gamma_d, \chi_0, T_*$) | $\omega_1 \to \omega_2$ ($<D=4$) | $P_{0,d}(T_*)$ ($1$ vs $2$) | $\lambda_d(T_*)$ ($1 \to 2$) | $T_{c,1} \to T_{c,2}$ | $T_{c,2}/T_{c,1}$ | Moment ratios (`stat / area / eqtime / fsum`) |
|---|---|---|---|---|---:|---|
| Single mode ($-0.85, 0.500, 0.05$) | $0.50 \to 1.89129$ | $3.42939675$ vs $3.42939675$ | $0.5907 \to 0.9825$ | $0.012101 \to 0.047329$ | **3.9113x** | `1.000 / 3.783 / 3.782 / 14.308` |
| Single mode ($-1.00, 0.405, 0.05$) | $0.50 \to 1.85451$ | $3.57622206$ vs $3.57622206$ | $0.5966 \to 0.9758$ | $0.012497 \to 0.046315$ | **3.7060x** | `1.000 / 3.709 / 3.709 / 13.757` |
| Smooth MMP ($\omega_{\mathrm{cut}}=6$, $-0.85, 0.500, 0.05$) | $\omega_{\mathrm{sf}}: 0.35 \to 4.6779$ | matched ($<10^{-11}$) | $0.5246 \to 0.9505$ | $0.006948 \to 0.042453$ | **6.1102x** | `1.000 / 3.806 / 3.726 / 7.116` |

   **Honest sum-rule caveat:** Fixed static susceptibility $\chi'(0) = 1.0000\times$ does **not** hold the integrated spectral area constant; `area`, `equal_time`, and `fsum` grow by the ratios shown in the rightmost column (in contrast to the 3-pole shifts of Theorem 2b, where any chosen sum rule is strictly conserved). Cutoff convergence across $W_{\mathrm{cut}} \in \{16, 32, 64, 96\}$ stabilizes $T_{c,2}/T_{c,1}$ at `3.9144x -> 3.9116x -> 3.9110x -> 3.9109x` and $|\Delta P_{0,d}| \le 2.1\times 10^{-4}$ at $W_{\mathrm{cut}} = 96$.

![Finite-bandwidth static-susceptibility crossing and nonlinear Tc shift](figures/fig3_finite_bw_crossing.png)

---

## Theorem 4 — Full 2D Square-Lattice Linearized Eliashberg Verification and C++17 Cross-Check

**Source:** `src/eliashberg_2d.cpp` (`g++ -std=c++17 -O2 -Wall -Wextra -Werror`, zero external dependencies, 1D+2D zero-aliased Cooley–Tukey FFT), `scripts/run_theorem_4.py`, `data/results_t4.json`, `data/crosscheck_cpp.json`.

Model: cuprate tight-binding dispersion $\xi_{\mathbf{k}} = -2t(\cos k_x + \cos k_y) - 4t'\cos k_x\cos k_y - \mu$ with $t=1$, $t'=-0.3$, fixed filling $n=0.85$ (self-consistent $\mu$ tracking with exact bare UV tail subtraction), $d_{\mathbf{k}} = \cos k_x - \cos k_y$, separable $\chi''(\mathbf{q}, \omega) = \hat{f}(\mathbf{q}) B(\omega)$ with $\frac{1}{N}\sum_{\mathbf{q}}\hat{f}(\mathbf{q}) = 1$, AF Lorentzian $\xi_{\mathrm{AF}} = 3a$ peaked at $(\pi,\pi)$, full self-consistent normal-state $\Sigma(\mathbf{k}, i\omega_n)$ (both $\operatorname{Re}\Sigma$ and $\operatorname{Im}\Sigma$), and common normal temperature $T_* = 0.045t$ ($N_k = 32$, $N_{\mathrm{pos}} = 48$, i.e. 96 fermionic Matsubara frequencies).

1. **Independent C++17 vs Python cross-check (`data/crosscheck_cpp.json`):** Maximum absolute discrepancies are `T1 = 5.99e-12`, `T2 = 6.94e-13`, `T3 = 1.07e-11`, and `T4_2d = 1.91e-10` (2D $N_k=16, N=24$: $\lambda_d$ agrees to `6.34e-12`, filling to `4.89e-13`, $\mu$ to `4.48e-11`, $\max|\operatorname{Im}\Sigma|$ to `2.47e-11`). Unprojected shifted power iteration discovers pure $B_{1g}$ ($d_{x^2-y^2}$) symmetry automatically (`b1g_err = 7.7e-9` and `5.5e-8`).
2. **Main 2D strictly upward shift (fixed $\hat{f}_{\mathrm{AF}}(\mathbf{q})$, fixed $\chi'(\mathbf{q},0) = 3.0$, fixed $n = 0.85$, matched $P_{0,d}(T_*)$):** Shifting $\omega_1 = 0.05t \to \omega_2 = 0.67693t$ keeps $P_{0,d}^{\mathrm{tail}}(T_*) = 1.01000391$ vs $1.01000390$ (diff $5.9\times 10^{-9}$) while raising $\lambda_d(T_*)$ from `0.32203` to `0.89791` (**`2.788x`**, both strictly normal state $< 1$!). At fixed cutoff $W_c = 12t$: $T_{c,2} = 0.03826t$ whereas $\lambda_d^{(1)}(T=0.010t) = 0.60118 < 1$, proving $T_{c,1} < 0.010t < T_{c,2} = 0.03826t < T_* = 0.045t$ (**at least a `3.83x` $T_c$ enhancement**!). Moment ratios $(2)/(1)$: `static = 1.000`, `area = 13.539`, `equal_time = 6.833`, `fsum = 183.295` (reported transparently).
3. **Full 2D three-pole fixed-`(area, P_{0,d}(T_*))` shift (zero sum-rule inflation!):** Redistributing fixed `area = 0.65` from $(\omega_1=0.05, a_1=0.05709) + (\omega_3=2.60, a_3=0.59291)$ into $(\omega_2=0.50, a_2=0.65)$ matches $P_{0,d}^{\mathrm{tail}}(T_*) = 1.047177851$ vs $1.047177858$ (diff $7.3\times 10^{-9}$) and boosts $\lambda_d(T_*)$ from `0.41270` to `0.71884` (**+74.2%**), while `equal_time` (`0.9207x`), `static` (`0.9491x`), and `fsum` (`0.2104x`) all **decrease**!
4. **Grid & Matsubara convergence at $T_* = 0.045t$:**

| $N_k$ | $N_{\mathrm{pos}}$ | $\lambda_d^{(1)}$ | $\lambda_d^{(2)}$ | $P_{0,d}^{(1)}$ | $P_{0,d}^{(2)}$ |
|---:|---:|---:|---:|---:|---:|
| 16 | 48 | 0.32825 | 0.92914 | 1.01569 | 1.02998 |
| 32 | 32 | 0.32202 | 0.89761 | 1.01000 | 1.01007 |
| **32** | **48** | **0.32203** | **0.89791** | **1.01000** | **1.01000** |
| 32 | 64 | 0.32204 | 0.89801 | 1.01001 | 1.01000 |
| 64 | 48 | 0.32155 | 0.89792 | 1.00943 | 1.00982 |

   Doubling $N_k: 32 \to 64$ shifts $\lambda_d^{(1,2)}$ by $\le 0.15\%$; increasing $N_{\mathrm{pos}}: 48 \to 64$ shifts $\lambda_d^{(1,2)}$ by $\le 0.011\%$.
5. **Apples-to-apples controls (at $\omega_1=0.05 \to \omega_2=0.6769, \chi_0=3.0, T_*=0.045$):**
   - Small-$\mathbf{q}$ ferromagnetic `fm` control: $\lambda_d: -0.3313 \to -0.9911$ (strictly repulsive; shifting weight up makes $d$-wave **more** repulsive!).
   - Incommensurate AF `ic` control ($\mathbf{Q} = (\pi\pm\pi/4, \pi), (\pi, \pi\pm\pi/4)$): $\lambda_d: 0.2687 \to 0.7203$ (`2.681x`, same sign as commensurate AF!).
   - Fixed-$\mu$ ($\mu = -0.9851$) control: $\lambda_d: 0.3220 \to 0.8847$ ($P_{0,d}$ drifts to $0.9996$, showing fixed-$n$ tracking shifts $\mu$ to $-1.0220$).
   - Undressed `bare_G0` control: $\lambda_d: 0.7978 \to 1.6845$ ($P_{0,d} \equiv 1.6998$, quantifying the strong self-energy suppression relative to dressed `G`).
6. **2D self-consistent functional derivative $\delta\lambda_d/\delta\chi''(\mathbf{q}, \omega)$ along $\mathbf{q}=(q,q)$:** Because `base1` is far above $T_c$ ($\lambda_d = 0.322 < |\gamma_d(\pi,\pi)|$), Theorem 1's $m=0$ residue $-(\gamma_d + \lambda_d)$ is **positive** (unlike at $T \approx T_c$ where $\lambda_d = 1$ forces the low-$\omega$ sign flip!). Accordingly, $\delta\lambda_d/\delta\chi''$ at $q=\pi$ is strictly positive (`+13.2` at $\omega = 0.67 T_*$, decaying as $1/\omega$ to `+0.60` at $\omega = 44 T_*$) and strongly suppressed at $q = 0.625\pi$ (`+1.37 -> +0.13`, 10x smaller), quantitatively verifying both the momentum ordering and the necessity of evaluating Dahm–Scalapino's low-$\omega$ sign-change diagnostic near $\lambda_d \approx 1$.

![Full 2D square-lattice Eliashberg crossing and functional derivative](figures/fig4_lattice2d_eliashberg.png)

---

## Theorem 5 — Dynamic Primary-Source Literature Audit

**Source:** `scripts/audit_literature.py`, `data/audit_report.json`, `data/primary_source_facts.json` (private PDF texts are **never** redistributed in the repository). `8` `checked_by_calculation` entries (**`4` programmatically flagged**, zero hardcoded booleans) and `6` `manual_reading_only` entries:

- **[FLAG] `AUD-01`:** `arXiv:1802.08007v1` Ref. [5] prints `G. Bergmann and D. Rainer, Zeitschrift für Physik, 263, 445 (1974)`, whereas Crossref DOI `10.1007/bf02351862` records `G. Bergmann and D. Rainer, Zeitschrift für Physik 263, 59–68 (Aug 1973)`.
- **[FLAG] `AUD-02`:** `arXiv:1802.08007v1` $\mathrm{YBCO}_{6.6}$ crossover $\sim 25\text{ meV}$ corresponds to `4.756 T_c` ($T_c=61\text{ K}$) and `4.145 T` ($T=70\text{ K}$), above our single-mode FS-projected $\gamma_d=-0.85$ crossover (`2.255 T`, 45.6% offset), reflecting momentum-averaged smaller-$|\gamma_d|$ tails, anisotropic $Z(\mathbf{k}, \omega)$, and bilayer dispersion.
- **[ok] `AUD-03`:** Monthoux & Scalapino (1994) optimal frequency $\sim 10\,T_c$ matches Theorem 1's $\omega_{\mathrm{opt}}/T_c = 9.241$ at $\gamma_d = -0.85$ (7.6% offset).
- **[FLAG] `AUD-04`:** High-$\omega$ power-law slope over $[60, 200]\,T$ is `-0.948` ($\gamma_d=-1.00$) and `-0.936` ($\gamma_d=-0.85$), within 6.4% of `-1.000` (subleading $O(\omega^{-3})$ and finite-$N$ effects); 2D momentum sign ordering matches $-\cos(q)/\omega$.
- **[ok] `AUD-05`:** Small-$\mathbf{q}$ suppression matches Yamase (`arXiv:2309.00679`) and `1802.08007` Fig. 3(b) (`fm = -0.331`, `ic = +0.269`, `af = +0.322`).
- **[ok] `AUD-06`:** Li et al. (`arXiv:1806.10633`) normal-state $\sim 20\text{ meV}$ peak in LSCO corresponds to `6.27 T_c` ($x=0.17, 37\text{ K}$) and `7.74 T_c` ($x=0.21, 30\text{ K}$), inside the pair-promoting window $> 4\,T_c$.
- **[FLAG] `AUD-07`:** Scope distinction vs accepted `#3849` (32-patch Ising reduced model, $g \le 10^{-12}$, $\Delta T_c \le 2.55\times 10^{-26}$).
- **[ok] `AUD-08`:** Internal 2D grid/Matsubara convergence verified ($\Delta_{N_k: 32\to 64} \le 0.15\%$, $\Delta_{N: 48\to 64} \le 0.011\%$).
