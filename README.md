# PC-2032: Spectral-Weight Redistribution Bounds and 2D Linearized Eliashberg Analysis

Partial result toward [Physics Commons PC-2032](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2032) (*Can shifting normal-state magnetic spectral weight raise the d-wave transition temperature?*).

Whereas accepted submission [#3849](https://github.com/OpenRSI-Foundation/physics-commons/issues/3849) resolved existence inside a 32-momentum patch reduced Ising pairing model ($0 < g \le 10^{-12}$), this repository analyzes the still-open **continuum / linearized Eliashberg / 2D square-lattice cuprate-like** problem with **strictly fixed momentum structure**, **zero auxiliary Ising variables**, and **strictly matched dressed intrinsic $d$-wave pairfield susceptibility $P_{0,d}(T_*)$** at a common normal-state temperature $T_* > \max(T_{c,1}, T_{c,2})$.

## Headline Results

1. **Theorem 1 (`scripts/prove_theorem_1.py`, `data/results_t1.json`):** Exact SymPy + 80-dps `python-flint` Arb theory of the $d$-wave Bergmann–Rainer derivative ($c_{m=0} = -2\pi T(\gamma_d + \lambda_d)\sum_n \psi_n^2/(\omega_n Z_n)$): exact cancellation at $\gamma_d=-1, \lambda_d=1$ ($\omega_{\mathrm{opt}}=7.475\,T_c$, Arb residual $\le 2.49\times 10^{-64}$), unique zero crossing for $|\gamma_d|<1$ ($\omega_0 = 2.255\,T_c$, $\omega_{\mathrm{opt}} = 9.241\,T_c$ at $\gamma_d=-0.85$, Arb residual $\le 7.07\times 10^{-65}$), continuously refined $\eta(\omega) = (\delta\lambda_d/\delta g)/(-\delta P_{0,d}/\delta g)$ peak shifting gently with $\gamma_d$ along $\lambda_d=1$ (`18.554 T_c` at $-1.00$, `18.746 T_c` at $-0.85$, `19.061 T_c` at $-0.70$, since $g_c^2$ varies across rows), and a fixed-$(\omega_b/T)$ strong-coupling reachability ceiling ($\Lambda_\infty(6)=1.7747 \implies |\gamma_d|\ge 0.5635$ only for $T_c/\omega_b \ge 1/6$, **not** $T_c=0$; $\Lambda_\infty(\omega_b/T)$ grows logarithmically to `4.4615` at $\omega_b/T=100$, and $\gamma_d=-0.5, g^2=1, \omega_b=1$ gives $T_c=0.04172$).
2. **Theorem 2 (`scripts/prove_theorem_2.py`, `data/results_t2.json`):** Exact **NO-GO** for strictly upward (first-order stochastically dominant) spectral shifts preserving both $P_{0,d}(T_*)$ and any of `area`, `equal_time`, `static`, or `fsum` in infinite-bandwidth FS-projected Eliashberg (analytic proof for `static` + 80-dps Arb zero-free derivative signs + dressed-$Z_n$ sweep); two-sided 3-pole pinching demonstrations (NOT low-to-high shifts — most weight moves **down** from $\omega_3=2.20$ to $\omega_2=0.45$, dropping area-weighted mean frequency to `0.219x–0.363x`: `area` `89.5%` down / `3.5055x`, `equal_time` `81.7%` area & `57.5%` $I_w$ down / `5.1410x`, `static` `93.3%` area & `24.0%` $I_w$ down / `2.1490x`, `fsum` `55.3%` area & `98.2%` $I_w$ down / `6.2974x`); plus a genuinely upward `PC-2032` shift matching $P_{0,d}(T_*)$ alone ($6.8288\times$, all 4 moment ratios reported).
3. **Theorem 3 (`scripts/prove_theorem_3.py`, `data/results_t3.json`):** Finite-bandwidth ($[-D,D], D=4t$) self-consistent Eliashberg breaks monotonicity for `static` $\chi'(0)$ (80-dps Arb dip certificate at $D=4, T=0.05$: $v(0.1)=-1.193, v(0.8)=-1.464, v(8.0)=-0.807$) while `area`, `equal_time`, and `fsum` remain monotonic. Gives strictly upward, in-band shifts with $T_* > \max(T_{c,1}, T_{c,2})$: $3.9113\times$ ($\gamma_d=-0.85$), $3.7060\times$ ($\gamma_d=-1.00$), and $6.1102\times$ for a smooth Millis–Monien–Pines spectrum (transparently noting `area`/`equal_time`/`fsum` growth at fixed $\chi'(0)$).
4. **Theorem 4 (`src/eliashberg_2d.cpp`, `scripts/run_theorem_4.py`, `data/results_t4.json`):** Full 2D square-lattice linearized Eliashberg ($t'=-0.3t, n=0.85, \xi_{\mathrm{AF}}=3a$, self-consistent $G(\mathbf{k}, i\omega_n)$ with $\mu$ tracking, zero-dependency ISO C++17 FFT solver) gives:
   - Strictly upward fixed-$\chi'(\mathbf{q},0)$ shift ($\omega: 0.05t \to 0.6769t$, $P_{0,d}$ diff $5.9\times 10^{-9}$): $\lambda_d(T_*): 0.3220 \to 0.8979$, $T_{c,1} < 0.010t < T_{c,2} = 0.03826t < T_* = 0.045t$ (`area`/`eqtime`/`fsum` growth reported).
   - Fixed-`area` (`0.65`) two-sided 3-pole 2D pinch (NOT a low-to-high shift; `8.78%` up $0.05\to 0.50t$, **`91.22%` down** $2.60\to 0.50t$, $\langle\omega\rangle: 2.376t\to 0.500t$, $P_{0,d}$ diff $7.3\times 10^{-9}$): $\lambda_d(T_*): 0.4127 \to 0.7188$ (**+74.2%**), while `equal_time` (`0.921x`), `static` (`0.949x`), and `fsum` (`0.210x`) all decrease.
   - Converged in $N_k$ ($32\to 64$: $\le 0.15\%$) and $N_{\mathrm{pos}}$ ($48\to 64$: $\le 0.011\%$), verified against independent Python/NumPy (`T1=5.99e-12`, `T2=6.94e-13`, `T3=1.07e-11`, `T4_2d=1.91e-10`), with `fm`, `ic`, `fixed_mu`, and `bare_G0` controls.
5. **Theorem 5 (`scripts/audit_literature.py`, `data/audit_report.json`):** Dynamic audit of 8 quantitative checks (4 flagged, including `arXiv:1802.08007v1` Ref. [5] citing *Z. Phys.* **263**, 445 (1974) vs Crossref `10.1007/bf02351862`: **263**, 59–68 (1973)) and 6 manual readings.

## Reproduction

```bash
./verify.sh
```

Requires `g++` (C++17), `python3` with `sympy`, `python-flint`, `numpy`, `scipy`, and `matplotlib`. `verify.sh` refuses `-O`, `-OO`, and `PYTHONOPTIMIZE=1` (exit code `2`), compiles `src/eliashberg_2d.cpp` with `-std=c++17 -O2 -Wall -Wextra -Werror`, runs Theorems 1–5, generates the 4 figures, executes 35 adversarial tamper tests, and verifies `manifest.json` SHA-256 checksums plus math/leak/`PYC_COUNT=0` hygiene.

## Files

- `proof.md` — self-contained mathematical statements, tables, figures, and honest scope
- `src/eliashberg_2d.cpp` — zero-dependency ISO C++17 FFT solver & cross-checker
- `scripts/` — `guard.py`, `prove_theorem_1.py`, `prove_theorem_2.py`, `prove_theorem_3.py`, `run_theorem_4.py`, `audit_literature.py`, `make_figures.py`, `tamper_tests.py`, `manifest_tool.py`, `check_md_hygiene.py`
- `data/` — JSON results, C++17 cross-check, primary-source metadata facts, audit report
- `figures/` — `fig1_br_derivatives.png` .. `fig4_lattice2d_eliashberg.png`
- `trace/events.jsonl` — redacted `pc-trace/1` provenance record
- `log.md` — chronological research and bug-catch log
- `manifest.json` — SHA-256 integrity manifest
- `LICENSE` — Apache-2.0 (code); prose & data under CC BY 4.0
