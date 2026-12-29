// Zero-dependency ISO C++17 solver and cross-checker for PC-2032:
//  - --crosscheck : Independent verification of Theorems 1, 2, 3
//  - --lattice2d  : Full 2D square-lattice linearized Eliashberg solver
//                   (self-consistent G(k, iwn), fixed filling n=0.85,
//                    exact zero-aliased 1D+2D Cooley-Tukey FFT convolution,
//                    convergence sweeps, functional-derivative map, controls)

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

namespace {

using cd = std::complex<double>;
constexpr double kPi = 3.141592653589793238462643383279502884;

std::size_t next_pow2(std::size_t n) {
    std::size_t p = 1;
    while (p < n) p <<= 1;
    return p;
}

void fft1d(std::vector<cd>& a, bool inverse) {
    const std::size_t n = a.size();
    for (std::size_t i = 1, j = 0; i < n; ++i) {
        std::size_t bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) std::swap(a[i], a[j]);
    }
    for (std::size_t len = 2; len <= n; len <<= 1) {
        const double ang = 2.0 * kPi / static_cast<double>(len) * (inverse ? 1.0 : -1.0);
        const cd wlen(std::cos(ang), std::sin(ang));
        for (std::size_t i = 0; i < n; i += len) {
            cd w(1.0, 0.0);
            const std::size_t half = len >> 1;
            for (std::size_t j = 0; j < half; ++j) {
                const cd u = a[i + j];
                const cd v = a[i + j + half] * w;
                a[i + j] = u + v;
                a[i + j + half] = u - v;
                w *= wlen;
            }
        }
    }
    if (inverse) {
        const double inv_n = 1.0 / static_cast<double>(n);
        for (cd& x : a) x *= inv_n;
    }
}

void fft2d_inplace(std::vector<cd>& a, std::size_t nk, bool inverse, std::vector<cd>& tmp) {
    tmp.resize(nk);
    for (std::size_t ix = 0; ix < nk; ++ix) {
        const std::size_t off = ix * nk;
        for (std::size_t iy = 0; iy < nk; ++iy) tmp[iy] = a[off + iy];
        fft1d(tmp, inverse);
        for (std::size_t iy = 0; iy < nk; ++iy) a[off + iy] = tmp[iy];
    }
    for (std::size_t iy = 0; iy < nk; ++iy) {
        for (std::size_t ix = 0; ix < nk; ++ix) tmp[ix] = a[ix * nk + iy];
        fft1d(tmp, inverse);
        for (std::size_t ix = 0; ix < nk; ++ix) a[ix * nk + iy] = tmp[ix];
    }
}

struct Pole {
    double weight;  // g2 for area-style, or chi0 for static-style depending on context
    double omega;
};

// Symmetric real matrix largest eigenpair via power iteration + Rayleigh quotient
double sym_max_eig(const std::vector<double>& A, std::size_t N, std::vector<double>& v,
                   int max_iter = 250, double tol = 1e-13) {
    v.assign(N, 1.0 / std::sqrt(static_cast<double>(N)));
    std::vector<double> w(N, 0.0);
    // Shift by diagonal positivity? A is nonnegative-ish; add tiny shift only if needed
    double eig_old = 0.0;
    for (int it = 0; it < max_iter; ++it) {
        for (std::size_t i = 0; i < N; ++i) {
            double s = 0.0;
            const double* row = &A[i * N];
            for (std::size_t j = 0; j < N; ++j) s += row[j] * v[j];
            w[i] = s;
        }
        double nrm = 0.0;
        double rq = 0.0;
        for (std::size_t i = 0; i < N; ++i) {
            nrm += w[i] * w[i];
            rq += v[i] * w[i];
        }
        nrm = std::sqrt(nrm);
        if (nrm == 0.0) return 0.0;
        const double inv = 1.0 / nrm;
        double diff = 0.0;
        for (std::size_t i = 0; i < N; ++i) {
            const double nv = w[i] * inv;
            diff = std::max(diff, std::abs(nv - v[i]));
            v[i] = nv;
        }
        if (it > 5 && std::abs(rq - eig_old) < tol * (1.0 + std::abs(rq)) && diff < tol * 10.0) {
            return rq;
        }
        eig_old = rq;
    }
    return eig_old;
}

template <typename F>
double brent_or_bisect(F&& f, double a, double b, double tol = 1e-12, int max_iter = 100) {
    double fa = f(a);
    double fb = f(b);
    if (fa * fb > 0.0) {
        std::cerr << "ERROR: Root not bracketed: [" << a << ", " << b << "] fa=" << fa << " fb=" << fb << "\n";
        std::exit(1);
    }
    for (int i = 0; i < max_iter; ++i) {
        const double m = 0.5 * (a + b);
        const double fm = f(m);
        if (std::abs(fm) < tol || std::abs(b - a) < tol * (1.0 + std::abs(m))) return m;
        if (fa * fm <= 0.0) {
            b = m;
            fb = fm;
        } else {
            a = m;
            fa = fm;
        }
    }
    return 0.5 * (a + b);
}

// ---------- FS-projected Eliashberg (Theorems 1 & 2) ----------
struct FsResult {
    double lam_d;
    double P0;
    double Z0;
    std::vector<double> psi;
    std::vector<double> Z;
    std::vector<double> wn;
};

FsResult solve_fs(double gamma_d, const std::vector<Pole>& poles_area, double T, std::size_t N) {
    std::vector<double> wn(N);
    for (std::size_t n = 0; n < N; ++n) wn[n] = (2.0 * static_cast<double>(n) + 1.0) * kPi * T;
    std::vector<double> lam(2 * N + 1, 0.0);
    for (std::size_t m = 0; m <= 2 * N; ++m) {
        const double nu = 2.0 * kPi * T * static_cast<double>(m);
        double s = 0.0;
        for (const auto& p : poles_area) s += p.weight * 2.0 * p.omega / (nu * nu + p.omega * p.omega);
        lam[m] = s;
    }
    std::vector<double> Z(N, 1.0);
    double acc = lam[0];
    double P0 = 0.0;
    for (std::size_t n = 0; n < N; ++n) {
        if (n > 0) acc += 2.0 * lam[n];
        Z[n] = 1.0 + (kPi * T / wn[n]) * acc;
        P0 += 2.0 * kPi * T / (wn[n] * Z[n]);
    }
    std::vector<double> sq(N);
    for (std::size_t n = 0; n < N; ++n) sq[n] = 1.0 / std::sqrt(wn[n] * Z[n]);
    std::vector<double> A(N * N);
    for (std::size_t i = 0; i < N; ++i) {
        for (std::size_t j = 0; j < N; ++j) {
            const std::size_t id = (i >= j) ? (i - j) : (j - i);
            const std::size_t is = i + j + 1;
            A[i * N + j] = kPi * T * (-gamma_d) * (lam[id] + lam[is]) * sq[i] * sq[j];
        }
    }
    std::vector<double> psi;
    const double eig = sym_max_eig(A, N, psi);
    if (!psi.empty() && psi[0] < 0.0) {
        for (double& x : psi) x = -x;
    }
    return {eig, P0, Z[0], psi, Z, wn};
}

std::pair<double, double> fs_br_deriv(double gamma_d, const std::vector<Pole>& poles_area,
                                      double T, double wp, std::size_t N) {
    const FsResult r = solve_fs(gamma_d, poles_area, T, N);
    std::vector<double> dl(2 * N + 1, 0.0);
    for (std::size_t m = 0; m <= 2 * N; ++m) {
        const double nu = 2.0 * kPi * T * static_cast<double>(m);
        dl[m] = 2.0 * wp / (nu * nu + wp * wp);
    }
    std::vector<double> dZ(N, 0.0);
    double acc = dl[0];
    double dP0 = 0.0;
    for (std::size_t n = 0; n < N; ++n) {
        if (n > 0) acc += 2.0 * dl[n];
        dZ[n] = (kPi * T / r.wn[n]) * acc;
        dP0 += -2.0 * kPi * T * dZ[n] / (r.wn[n] * r.Z[n] * r.Z[n]);
    }
    std::vector<double> wpsi(N);
    for (std::size_t n = 0; n < N; ++n) wpsi[n] = r.psi[n] / std::sqrt(r.wn[n] * r.Z[n]);
    double dk = 0.0;
    double dz = 0.0;
    for (std::size_t i = 0; i < N; ++i) {
        double s = 0.0;
        for (std::size_t j = 0; j < N; ++j) {
            const std::size_t id = (i >= j) ? (i - j) : (j - i);
            const std::size_t is = i + j + 1;
            s += (dl[id] + dl[is]) * wpsi[j];
        }
        dk += wpsi[i] * s;
        dz += -r.lam_d * r.psi[i] * r.psi[i] * dZ[i] / r.Z[i];
    }
    dk *= kPi * T * (-gamma_d);
    return {dk + dz, dP0};
}

// ---------- Flat-DOS self-consistent Eliashberg (Theorem 3) ----------
struct FlatResult {
    double lam_d;
    double P0;
    double S0_over_w0;
};

FlatResult solve_flat_sc(double D, const std::vector<Pole>& poles_static, double gamma_d,
                         double T, double Wcut = 40.0) {
    const std::size_t N = std::max<std::size_t>(64, static_cast<std::size_t>(std::ceil(Wcut / (2.0 * kPi * T))));
    std::vector<double> wn(N);
    for (std::size_t n = 0; n < N; ++n) wn[n] = (2.0 * static_cast<double>(n) + 1.0) * kPi * T;
    std::vector<double> lam(2 * N + 1, 0.0);
    for (std::size_t m = 0; m <= 2 * N; ++m) {
        const double nu = 2.0 * kPi * T * static_cast<double>(m);
        double s = 0.0;
        for (const auto& p : poles_static) s += p.weight * (p.omega * p.omega) / (nu * nu + p.omega * p.omega);
        lam[m] = s;
    }
    std::vector<double> S(N, 0.0), S_new(N, 0.0), g(N, 0.0);
    for (int it = 0; it < 300; ++it) {
        double max_val = 0.0;
        for (std::size_t n = 0; n < N; ++n) g[n] = 2.0 * std::atan(D / (wn[n] + S[n]));
        double max_err = 0.0;
        for (std::size_t i = 0; i < N; ++i) {
            double s = 0.0;
            for (std::size_t j = 0; j < N; ++j) {
                const std::size_t id = (i >= j) ? (i - j) : (j - i);
                const std::size_t is = i + j + 1;
                s += (lam[id] - lam[is]) * g[j];
            }
            S_new[i] = T * s;
            max_err = std::max(max_err, std::abs(S_new[i] - S[i]));
            max_val = std::max(max_val, std::abs(S_new[i]));
        }
        if (max_err < 1e-12 * (1.0 + max_val)) {
            S = S_new;
            break;
        }
        for (std::size_t i = 0; i < N; ++i) S[i] = 0.5 * S[i] + 0.5 * S_new[i];
    }
    double P0 = 0.0;
    std::vector<double> sq(N);
    for (std::size_t n = 0; n < N; ++n) {
        const double u = wn[n] + S[n];
        const double gn = 2.0 * std::atan(D / u);
        P0 += 2.0 * T * gn / u;
        sq[n] = std::sqrt(gn / u);
    }
    std::vector<double> A(N * N);
    for (std::size_t i = 0; i < N; ++i) {
        for (std::size_t j = 0; j < N; ++j) {
            const std::size_t id = (i >= j) ? (i - j) : (j - i);
            const std::size_t is = i + j + 1;
            A[i * N + j] = T * (-gamma_d) * (lam[id] + lam[is]) * sq[i] * sq[j];
        }
    }
    std::vector<double> psi;
    const double eig = sym_max_eig(A, N, psi);
    return {eig, P0, S[0] / wn[0]};
}

// ---------- Full 2D Square-Lattice Linearized Eliashberg (Theorem 4) ----------
struct Lattice2DConfig {
    std::size_t nk = 32;
    std::size_t n_pos = 48;  // N -> 2*N fermionic frequencies n in [-N, N-1]
    double tp = -0.3;
    double target_n = 0.85;
    double xi_corr = 2.0;
    std::string q_mode = "af";  // "af", "ic", "fm"
    bool self_consistent = true;
    bool fixed_density = true;
    double mu_fixed = -1.0;
    double T = 0.05;
    double g2_scale = 1.0;  // overall multiplier on V_eff
    std::vector<Pole> poles_area;  // D(nu_m) = sum weight * 2w/(nu_m^2+w^2)
    // Optional extra perturbation for functional derivative (star along (q,q))
    double pert_eps = 0.0;
    double pert_q_frac = 1.0;  // q = pert_q_frac * pi
    double pert_omega = 0.2;
    bool project_b1g = true;
    int max_sc_iter = 120;
    double sc_tol = 1e-9;
};

struct Lattice2DResult {
    double lam_d;
    double P0_raw;
    double P0_tail;
    double mu;
    double filling;
    double max_im_sigma;
    double b1g_check;
    double lam_unproj;
    int sc_iters;
    int eig_iters;
};

void build_fq(const Lattice2DConfig& cfg, std::vector<double>& fq) {
    const std::size_t nk = cfg.nk;
    const std::size_t ns = nk * nk;
    fq.assign(ns, 0.0);
    const double x2 = cfg.xi_corr * cfg.xi_corr;
    for (std::size_t ix = 0; ix < nk; ++ix) {
        const double qx = 2.0 * kPi * static_cast<double>(ix) / static_cast<double>(nk);
        for (std::size_t iy = 0; iy < nk; ++iy) {
            const double qy = 2.0 * kPi * static_cast<double>(iy) / static_cast<double>(nk);
            double v = 0.0;
            if (cfg.q_mode == "af") {
                v = 1.0 / (1.0 + x2 * (2.0 + std::cos(qx) + std::cos(qy)));
            } else if (cfg.q_mode == "fm") {
                v = 1.0 / (1.0 + x2 * (2.0 - std::cos(qx) - std::cos(qy)));
            } else if (cfg.q_mode == "ic") {
                const double d = 0.25 * kPi;
                const double qs[4][2] = {{kPi + d, kPi}, {kPi - d, kPi}, {kPi, kPi + d}, {kPi, kPi - d}};
                for (int c = 0; c < 4; ++c) {
                    v += 1.0 / (1.0 + x2 * (2.0 - std::cos(qx - qs[c][0]) - std::cos(qy - qs[c][1])));
                }
            } else {
                std::cerr << "Unknown q_mode: " << cfg.q_mode << "\n";
                std::exit(1);
            }
            fq[ix * nk + iy] = v;
        }
    }
    double mean = 0.0;
    for (double x : fq) mean += x;
    mean /= static_cast<double>(ns);
    for (double& x : fq) x /= mean;
}

class Lattice2DSolver {
public:
    explicit Lattice2DSolver(const Lattice2DConfig& cfg) : cfg_(cfg) {
        nk_ = cfg_.nk;
        ns_ = nk_ * nk_;
        nf_ = 2 * cfg_.n_pos;
        lf_ = next_pow2(2 * nf_);  // >= 4*n_pos, zero-aliased linear convolution
        eps_k_.resize(ns_);
        dk_.resize(ns_);
        wn_.resize(nf_);
        for (std::size_t ix = 0; ix < nk_; ++ix) {
            const double kx = 2.0 * kPi * static_cast<double>(ix) / static_cast<double>(nk_);
            for (std::size_t iy = 0; iy < nk_; ++iy) {
                const double ky = 2.0 * kPi * static_cast<double>(iy) / static_cast<double>(nk_);
                eps_k_[ix * nk_ + iy] = -2.0 * (std::cos(kx) + std::cos(ky))
                                        - 4.0 * cfg_.tp * std::cos(kx) * std::cos(ky);
                dk_[ix * nk_ + iy] = std::cos(kx) - std::cos(ky);
            }
        }
        for (std::size_t j = 0; j < nf_; ++j) {
            const long n = static_cast<long>(j) - static_cast<long>(cfg_.n_pos);
            wn_[j] = (2.0 * static_cast<double>(n) + 1.0) * kPi * cfg_.T;
        }
        // Build V_fft(r, m) = f_fft(r) * D_fft(m) [+ optional star perturbation for functional deriv]
        std::vector<double> fq;
        build_fq(cfg_, fq);
        std::vector<cd> fq_c(ns_);
        for (std::size_t i = 0; i < ns_; ++i) fq_c[i] = cd(cfg_.g2_scale * fq[i], 0.0);
        std::vector<cd> tmp;
        fft2d_inplace(fq_c, nk_, false, tmp);

        std::vector<cd> d_pad(lf_, cd(0.0, 0.0));
        auto eval_D = [&](long m) {
            const double nu = 2.0 * kPi * cfg_.T * static_cast<double>(m);
            double s = 0.0;
            for (const auto& p : cfg_.poles_area) s += p.weight * 2.0 * p.omega / (nu * nu + p.omega * p.omega);
            return s;
        };
        d_pad[0] = cd(eval_D(0), 0.0);
        for (std::size_t m = 1; m < nf_; ++m) {
            const double v = eval_D(static_cast<long>(m));
            d_pad[m] = cd(v, 0.0);
            d_pad[lf_ - m] = cd(v, 0.0);
        }
        fft1d(d_pad, false);

        use_pert_ = (cfg_.pert_eps != 0.0);
        fq_fft_ = std::move(fq_c);
        d_fft_ = std::move(d_pad);
        if (use_pert_) {
            // Build C4v star mask of q = (pert_q_frac*pi, pert_q_frac*pi) with BZ average 1.0
            const long qidx = std::llround(cfg_.pert_q_frac * 0.5 * static_cast<double>(nk_)) % static_cast<long>(nk_);
            const std::size_t qa = static_cast<std::size_t>((qidx + static_cast<long>(nk_)) % static_cast<long>(nk_));
            const std::size_t qb = (nk_ - qa) % nk_;
            std::vector<double> smask(ns_, 0.0);
            smask[qa * nk_ + qa] = 1.0;
            smask[qa * nk_ + qb] = 1.0;
            smask[qb * nk_ + qa] = 1.0;
            smask[qb * nk_ + qb] = 1.0;
            double sm = 0.0;
            for (double x : smask) sm += x;
            p_fft_.assign(ns_, cd(0.0, 0.0));
            for (std::size_t i = 0; i < ns_; ++i) p_fft_[i] = cd(cfg_.pert_eps * smask[i] * (static_cast<double>(ns_) / sm), 0.0);
            fft2d_inplace(p_fft_, nk_, false, tmp);
            pd_fft_.assign(lf_, cd(0.0, 0.0));
            auto eval_Dp = [&](long m) {
                const double nu = 2.0 * kPi * cfg_.T * static_cast<double>(m);
                return 2.0 * cfg_.pert_omega / (nu * nu + cfg_.pert_omega * cfg_.pert_omega);
            };
            pd_fft_[0] = cd(eval_Dp(0), 0.0);
            for (std::size_t m = 1; m < nf_; ++m) {
                const double v = eval_Dp(static_cast<long>(m));
                pd_fft_[m] = cd(v, 0.0);
                pd_fft_[lf_ - m] = cd(v, 0.0);
            }
            fft1d(pd_fft_, false);
        }
        buf_k_.resize(ns_);
        buf_f_.resize(lf_);
        work_.resize(nf_ * ns_);
        if (use_pert_) work2_.resize(nf_ * ns_);
    }

    // Y(k, n) = (1/N) sum_{k', n'} V(k-k', n-n') X(k', n')
    void convolve(const std::vector<cd>& X, std::vector<cd>& Y,
                  const std::vector<cd>& fq_f, const std::vector<cd>& d_f) {
        const double inv_ns = 1.0 / static_cast<double>(ns_);
        // Step 1: 2D FFT per frequency slice and multiply by fq_f
        for (std::size_t j = 0; j < nf_; ++j) {
            const std::size_t off = j * ns_;
            for (std::size_t i = 0; i < ns_; ++i) buf_k_[i] = X[off + i];
            fft2d_inplace(buf_k_, nk_, false, tmp_);
            for (std::size_t i = 0; i < ns_; ++i) Y[off + i] = buf_k_[i] * fq_f[i] * inv_ns;
        }
        // Step 2: 1D FFT along frequency per r-point and multiply by d_f
        for (std::size_t i = 0; i < ns_; ++i) {
            for (std::size_t j = 0; j < nf_; ++j) buf_f_[j] = Y[j * ns_ + i];
            for (std::size_t j = nf_; j < lf_; ++j) buf_f_[j] = cd(0.0, 0.0);
            fft1d(buf_f_, false);
            for (std::size_t j = 0; j < lf_; ++j) buf_f_[j] *= d_f[j];
            fft1d(buf_f_, true);
            for (std::size_t j = 0; j < nf_; ++j) Y[j * ns_ + i] = buf_f_[j];
        }
        // Step 3: inverse 2D FFT per frequency slice
        for (std::size_t j = 0; j < nf_; ++j) {
            const std::size_t off = j * ns_;
            for (std::size_t i = 0; i < ns_; ++i) buf_k_[i] = Y[off + i];
            fft2d_inplace(buf_k_, nk_, true, tmp_);
            for (std::size_t i = 0; i < ns_; ++i) Y[off + i] = buf_k_[i];
        }
    }

    void apply_V(const std::vector<cd>& X, std::vector<cd>& Y) {
        convolve(X, Y, fq_fft_, d_fft_);
        if (use_pert_) {
            convolve(X, work2_, p_fft_, pd_fft_);
            for (std::size_t i = 0; i < nf_ * ns_; ++i) Y[i] += work2_[i];
        }
    }

    double compute_filling(double mu, const std::vector<cd>& sig) const {
        double n_bare = 0.0;
        double n_diff = 0.0;
        for (std::size_t i = 0; i < ns_; ++i) {
            const double xi = eps_k_[i] - mu;
            const double x = std::max(-60.0, std::min(60.0, xi / cfg_.T));
            n_bare += 2.0 / (std::exp(x) + 1.0);
        }
        for (std::size_t j = 0; j < nf_; ++j) {
            const double w = wn_[j];
            const std::size_t off = j * ns_;
            for (std::size_t i = 0; i < ns_; ++i) {
                const double xi = eps_k_[i] - mu;
                const cd g = cd(1.0, 0.0) / (cd(-xi, w) - sig[off + i]);
                const cd g0 = cd(1.0, 0.0) / cd(-xi, w);
                n_diff += 2.0 * cfg_.T * (g.real() - g0.real());
            }
        }
        return (n_bare + n_diff) / static_cast<double>(ns_);
    }

    double solve_mu(const std::vector<cd>& sig, double mu_guess) const {
        if (!cfg_.fixed_density) return cfg_.mu_fixed;
        double a = mu_guess - 1.5;
        double b = mu_guess + 1.5;
        while (compute_filling(a, sig) > cfg_.target_n) a -= 1.0;
        while (compute_filling(b, sig) < cfg_.target_n) b += 1.0;
        return brent_or_bisect([&](double m) { return compute_filling(m, sig) - cfg_.target_n; }, a, b, 1e-11, 80);
    }

    void project_b1g_even(std::vector<double>& phi) const {
        std::vector<double> out(nf_ * ns_, 0.0);
        for (std::size_t j = 0; j < nf_; ++j) {
            const std::size_t jr = nf_ - 1 - j;
            const std::size_t off = j * ns_;
            const std::size_t offr = jr * ns_;
            for (std::size_t ix = 0; ix < nk_; ++ix) {
                const std::size_t mx = (nk_ - ix) % nk_;
                for (std::size_t iy = 0; iy < nk_; ++iy) {
                    const std::size_t my = (nk_ - iy) % nk_;
                    double s = phi[off + ix * nk_ + iy] + phi[off + mx * nk_ + iy]
                             + phi[off + ix * nk_ + my] + phi[off + mx * nk_ + my]
                             - phi[off + iy * nk_ + ix] - phi[off + my * nk_ + ix]
                             - phi[off + iy * nk_ + mx] - phi[off + my * nk_ + mx];
                    s += phi[offr + ix * nk_ + iy] + phi[offr + mx * nk_ + iy]
                       + phi[offr + ix * nk_ + my] + phi[offr + mx * nk_ + my]
                       - phi[offr + iy * nk_ + ix] - phi[offr + my * nk_ + ix]
                       - phi[offr + iy * nk_ + mx] - phi[offr + my * nk_ + mx];
                    out[off + ix * nk_ + iy] = s / 16.0;
                }
            }
        }
        phi.swap(out);
    }

    double run_power_iter(const std::vector<double>& absG, bool proj_b1g, int& iters_out, double& b1g_err,
                          double shift = 0.0) {
        std::vector<double> phi(nf_ * ns_, 0.0), nphi(nf_ * ns_, 0.0);
        std::vector<cd> inp(nf_ * ns_);
        for (std::size_t j = 0; j < nf_; ++j) {
            const std::size_t off = j * ns_;
            const double fw = 1.0 / std::sqrt(wn_[j] * wn_[j] + 1.0);
            for (std::size_t i = 0; i < ns_; ++i) {
                if (proj_b1g) {
                    phi[off + i] = dk_[i] * fw;
                } else {
                    // Generic even-frequency seed mixing s, d, g, extended-s
                    const std::size_t ix = i / nk_, iy = i % nk_;
                    const double kx = 2.0 * kPi * static_cast<double>(ix) / static_cast<double>(nk_);
                    const double ky = 2.0 * kPi * static_cast<double>(iy) / static_cast<double>(nk_);
                    phi[off + i] = (0.3 + 0.7 * dk_[i] + 0.25 * (std::cos(kx) + std::cos(ky))
                                    + 0.2 * std::sin(kx) * std::sin(ky)) * fw;
                }
            }
        }
        double nrm = 0.0;
        for (double x : phi) nrm += x * x;
        nrm = std::sqrt(nrm);
        for (double& x : phi) x /= nrm;

        // If shift <= 0, first allow convergence to spectral radius; caller can pass shift > |lam_min|
        // to target the algebraically largest (most attractive) eigenvalue!
        double eig_old = 0.0;
        iters_out = 0;
        const int max_it = (shift > 0.0) ? 400 : 180;
        for (int it = 1; it <= max_it; ++it) {
            for (std::size_t i = 0; i < nf_ * ns_; ++i) inp[i] = cd(absG[i] * phi[i], 0.0);
            apply_V(inp, work_);
            double rq = 0.0;
            double nn = 0.0;
            for (std::size_t i = 0; i < nf_ * ns_; ++i) {
                const double val = -cfg_.T * absG[i] * work_[i].real();
                nphi[i] = val;
            }
            if (proj_b1g) project_b1g_even(nphi);
            for (std::size_t i = 0; i < nf_ * ns_; ++i) {
                rq += phi[i] * nphi[i];
                const double sv = nphi[i] + shift * phi[i];
                nphi[i] = sv;
                nn += sv * sv;
            }
            nn = std::sqrt(nn);
            if (nn == 0.0) return 0.0;
            const double inv = 1.0 / nn;
            double diff = 0.0;
            for (std::size_t i = 0; i < nf_ * ns_; ++i) {
                const double nv = nphi[i] * inv;
                diff = std::max(diff, std::abs(nv - phi[i]));
                phi[i] = nv;
            }
            iters_out = it;
            if (it > 5 && std::abs(rq - eig_old) < 1e-10 * (1.0 + std::abs(rq)) && diff < 1e-7) {
                eig_old = rq;
                break;
            }
            eig_old = rq;
        }
        // Check B1g purity
        std::vector<double> pchk = phi;
        project_b1g_even(pchk);
        double num = 0.0, den = 0.0;
        for (std::size_t i = 0; i < nf_ * ns_; ++i) {
            const double d = pchk[i] - phi[i];
            num += d * d;
            den += phi[i] * phi[i];
        }
        b1g_err = std::sqrt(num / std::max(1e-30, den));
        return eig_old;
    }

    Lattice2DResult solve(bool check_unproj = false, const std::vector<cd>* sig_init = nullptr,
                          std::vector<cd>* sig_out = nullptr, double mu_init = -999.0) {
        std::vector<cd> sig(nf_ * ns_, cd(0.0, 0.0));
        if (sig_init && sig_init->size() == nf_ * ns_) sig = *sig_init;
        std::vector<cd> G(nf_ * ns_, cd(0.0, 0.0));
        double mu = (mu_init > -900.0) ? mu_init : solve_mu(sig, cfg_.mu_fixed);
        int sc_iters = 0;
        if (cfg_.self_consistent) {
            for (int it = 1; it <= cfg_.max_sc_iter; ++it) {
                for (std::size_t j = 0; j < nf_; ++j) {
                    const double w = wn_[j];
                    const std::size_t off = j * ns_;
                    for (std::size_t i = 0; i < ns_; ++i) {
                        const double xi = eps_k_[i] - mu;
                        G[off + i] = cd(1.0, 0.0) / (cd(-xi, w) - sig[off + i]);
                    }
                }
                apply_V(G, work_);
                double max_err = 0.0, max_val = 0.0;
                for (std::size_t i = 0; i < nf_ * ns_; ++i) {
                    const cd sn = cfg_.T * work_[i];
                    max_err = std::max(max_err, std::abs(sn - sig[i]));
                    max_val = std::max(max_val, std::abs(sn));
                }
                const double mix = (sig_init || it < 5) ? 0.5 : 0.45;
                for (std::size_t i = 0; i < nf_ * ns_; ++i) {
                    sig[i] = (1.0 - mix) * sig[i] + mix * (cfg_.T * work_[i]);
                }
                const double mu_new = solve_mu(sig, mu);
                const double mu_err = std::abs(mu_new - mu);
                mu = mu_new;
                sc_iters = it;
                if (max_err < cfg_.sc_tol * (1.0 + max_val) && mu_err < cfg_.sc_tol) break;
            }
        }
        if (sig_out) *sig_out = sig;
        std::vector<double> absG(nf_ * ns_, 0.0);
        double max_im = 0.0;
        double P0_raw = 0.0;
        double P0_diff = 0.0;
        for (std::size_t j = 0; j < nf_; ++j) {
            const double w = wn_[j];
            const std::size_t off = j * ns_;
            for (std::size_t i = 0; i < ns_; ++i) {
                const double xi = eps_k_[i] - mu;
                const cd g = cd(1.0, 0.0) / (cd(-xi, w) - sig[off + i]);
                G[off + i] = g;
                const double ag2 = std::norm(g);
                const double ag02 = 1.0 / (w * w + xi * xi);
                absG[off + i] = std::sqrt(ag2);
                const double d2 = dk_[i] * dk_[i];
                P0_raw += cfg_.T * d2 * ag2;
                P0_diff += cfg_.T * d2 * (ag2 - ag02);
                max_im = std::max(max_im, std::abs(sig[off + i].imag()));
            }
        }
        double P0_bare_exact = 0.0;
        for (std::size_t i = 0; i < ns_; ++i) {
            const double xi = eps_k_[i] - mu;
            const double b = (std::abs(xi) < 1e-10)
                                 ? (1.0 / (4.0 * cfg_.T))
                                 : (std::tanh(xi / (2.0 * cfg_.T)) / (2.0 * xi));
            P0_bare_exact += dk_[i] * dk_[i] * b;
        }
        P0_raw /= static_cast<double>(ns_);
        const double P0_tail = (P0_bare_exact + P0_diff) / static_cast<double>(ns_);
        const double filling = compute_filling(mu, sig);

        int eig_iters = 0;
        double b1g_err = 0.0;
        const double lam_d = run_power_iter(absG, cfg_.project_b1g, eig_iters, b1g_err, 0.0);
        double lam_unproj = lam_d;
        if (check_unproj) {
            int ui = 0;
            double ub = 0.0;
            const double lam_spec = run_power_iter(absG, false, ui, ub, 0.0);
            const double shift = std::max(1.0, std::abs(lam_spec) * 1.5);
            lam_unproj = run_power_iter(absG, false, ui, ub, shift);
            b1g_err = ub;
        }
        return {lam_d, P0_raw, P0_tail, mu, filling, max_im, b1g_err, lam_unproj, sc_iters, eig_iters};
    }

private:
    Lattice2DConfig cfg_;
    std::size_t nk_, ns_, nf_, lf_;
    std::vector<double> eps_k_, dk_, wn_;
    std::vector<cd> fq_fft_, d_fft_, p_fft_, pd_fft_;
    std::vector<cd> buf_k_, buf_f_, tmp_, work_, work2_;
    bool use_pert_ = false;
};

int run_crosscheck() {
    std::cout << std::setprecision(15);
    // T1: FS-projected Eliashberg at T=0.05, wb=0.30, N=400
    const double T = 0.05, wb = 0.30;
    const std::size_t N = 400;
    const double g2_m1 = brent_or_bisect([&](double g) { return solve_fs(-1.0, {{g, wb}}, T, N).lam_d - 1.0; }, 0.05, 1.0);
    const double g2_85 = brent_or_bisect([&](double g) { return solve_fs(-0.85, {{g, wb}}, T, N).lam_d - 1.0; }, 0.05, 1.5);
    const FsResult r_m1 = solve_fs(-1.0, {{g2_m1, wb}}, T, N);
    const FsResult r_85 = solve_fs(-0.85, {{g2_85, wb}}, T, N);
    const auto br_m1_6 = fs_br_deriv(-1.0, {{g2_m1, wb}}, T, 0.30, N);
    const auto br_85_02 = fs_br_deriv(-0.85, {{g2_85, wb}}, T, 0.02, N);
    const auto br_85_6 = fs_br_deriv(-0.85, {{g2_85, wb}}, T, 0.30, N);
    const auto br_85_20 = fs_br_deriv(-0.85, {{g2_85, wb}}, T, 1.00, N);
    const double lam_sc = solve_fs(-1.0, {{10000.0, wb}}, T, 500).lam_d;

    // T2: 3-pole fixed-(area, P0) demo at gd=-0.85, T*=0.08, Wc=40
    const double T_s2 = 0.08, Wc2 = 40.0;
    const std::size_t N_s2 = static_cast<std::size_t>(std::llround(Wc2 / (2.0 * kPi * T_s2)));
    const double w1 = 0.05, w2 = 0.45, w3 = 2.20, g2_t = 0.40;
    const auto s2_2 = solve_fs(-0.85, {{g2_t, w2}}, T_s2, N_s2);
    const double g1_sol = brent_or_bisect([&](double g1) {
        return solve_fs(-0.85, {{g1, w1}, {g2_t - g1, w3}}, T_s2, N_s2).P0 - s2_2.P0;
    }, 1e-6 * g2_t, 0.999 * g2_t, 1e-13);
    const double g3_sol = g2_t - g1_sol;
    auto solve_t2_T = [&](const std::vector<Pole>& ps, double t) {
        const std::size_t nt = std::max<std::size_t>(80, static_cast<std::size_t>(std::llround(Wc2 / (2.0 * kPi * t))));
        return solve_fs(-0.85, ps, t, nt).lam_d - 1.0;
    };
    const double Tc1_t2 = brent_or_bisect([&](double t) { return solve_t2_T({{g1_sol, w1}, {g3_sol, w3}}, t); }, 0.004, T_s2, 1e-12);
    const double Tc2_t2 = brent_or_bisect([&](double t) { return solve_t2_T({{g2_t, w2}}, t); }, 0.004, T_s2, 1e-12);

    // T3: Flat-DOS self-consistent fixed-static upward shift D=4, chi0=0.5, gd=-0.85, T*=0.05, w1=0.5
    const double D = 4.0, chi0 = 0.5, T_s3 = 0.05, wf1 = 0.5;
    const FlatResult f1 = solve_flat_sc(D, {{chi0, wf1}}, -0.85, T_s3, 40.0);
    const double wf2 = brent_or_bisect([&](double w) {
        return solve_flat_sc(D, {{chi0, w}}, -0.85, T_s3, 40.0).P0 - f1.P0;
    }, 1.1, 3.8, 1e-12);
    const FlatResult f2 = solve_flat_sc(D, {{chi0, wf2}}, -0.85, T_s3, 40.0);
    const double Tc1_t3 = brent_or_bisect([&](double t) { return solve_flat_sc(D, {{chi0, wf1}}, -0.85, t, 40.0).lam_d - 1.0; }, 0.002, T_s3, 1e-11);
    const double Tc2_t3 = brent_or_bisect([&](double t) { return solve_flat_sc(D, {{chi0, wf2}}, -0.85, t, 40.0).lam_d - 1.0; }, 0.002, T_s3, 1e-11);

    // T4 quick exact check at Nk=16, N=24 (matched identically in Python)
    Lattice2DConfig c16;
    c16.nk = 16;
    c16.n_pos = 24;
    c16.T = 0.05;
    c16.q_mode = "af";
    c16.poles_area = {{0.25, 0.30}};
    c16.g2_scale = 1.0;
    Lattice2DSolver s16(c16);
    const Lattice2DResult r16 = s16.solve(true);

    std::cout << "{\n";
    std::cout << "  \"t1\": {\n";
    std::cout << "    \"g2c_m1\": " << g2_m1 << ", \"P0_m1\": " << r_m1.P0 << ", \"Z0_m1\": " << r_m1.Z0 << ",\n";
    std::cout << "    \"g2c_85\": " << g2_85 << ", \"P0_85\": " << r_85.P0 << ", \"Z0_85\": " << r_85.Z0 << ",\n";
    std::cout << "    \"dlam_m1_w6T\": " << br_m1_6.first << ", \"dP0_m1_w6T\": " << br_m1_6.second << ",\n";
    std::cout << "    \"dlam_85_w04T\": " << br_85_02.first << ", \"dlam_85_w6T\": " << br_85_6.first << ", \"dlam_85_w20T\": " << br_85_20.first << ",\n";
    std::cout << "    \"Lambda_g10000_wb6T\": " << lam_sc << "\n";
    std::cout << "  },\n";
    std::cout << "  \"t2_area_3pole\": {\n";
    std::cout << "    \"g1\": " << g1_sol << ", \"g3\": " << g3_sol << ", \"P0_2\": " << s2_2.P0 << ",\n";
    std::cout << "    \"Tc1\": " << Tc1_t2 << ", \"Tc2\": " << Tc2_t2 << "\n";
    std::cout << "  },\n";
    std::cout << "  \"t3_flat_static\": {\n";
    std::cout << "    \"w1\": " << wf1 << ", \"w2\": " << wf2 << ", \"P0_1\": " << f1.P0 << ", \"P0_2\": " << f2.P0 << ",\n";
    std::cout << "    \"lam1_Ts\": " << f1.lam_d << ", \"lam2_Ts\": " << f2.lam_d << ", \"Tc1\": " << Tc1_t3 << ", \"Tc2\": " << Tc2_t3 << "\n";
    std::cout << "  },\n";
    std::cout << "  \"t4_nk16_n24\": {\n";
    std::cout << "    \"lam_d\": " << r16.lam_d << ", \"lam_unproj\": " << r16.lam_unproj << ", \"b1g_err\": " << r16.b1g_check
              << ", \"P0_raw\": " << r16.P0_raw << ", \"P0_tail\": " << r16.P0_tail << ", \"mu\": " << r16.mu
              << ", \"filling\": " << r16.filling << ", \"max_im_sigma\": " << r16.max_im_sigma << "\n";
    std::cout << "  }\n";
    std::cout << "}\n";
    return 0;
}

int run_lattice2d() {
    std::cout << std::setprecision(12);
    const double xi_2d = 3.0;
    auto solve_2d_static = [&](std::size_t nk, std::size_t n_pos, double T, const std::string& qm,
                               const std::vector<Pole>& ps_stat, bool sc, bool fix_n, double mu_fix = -1.0,
                               bool check_unproj = false) {
        Lattice2DConfig c;
        c.nk = nk;
        c.n_pos = n_pos;
        c.xi_corr = xi_2d;
        c.T = T;
        c.q_mode = qm;
        c.self_consistent = sc;
        c.fixed_density = fix_n;
        c.mu_fixed = mu_fix;
        c.g2_scale = 1.0;
        for (const auto& p : ps_stat) c.poles_area.push_back({0.5 * p.weight * p.omega, p.omega});
        Lattice2DSolver s(c);
        return s.solve(check_unproj);
    };

    const double T_star = 0.045;
    const double w1_s = 0.05;
    const double chi0 = 3.0;
    std::vector<double> w_scan = {0.05, 0.10, 0.18, 0.30, 0.45, 0.60, 0.85, 1.20, 1.80};
    std::vector<std::tuple<double, double, double, double, double>> scan_rows;
    std::size_t idx_min = 0;
    double p_min = 1e30;
    for (std::size_t i = 0; i < w_scan.size(); ++i) {
        const double w = w_scan[i];
        const auto r = solve_2d_static(32, 48, T_star, "af", {{chi0, w}}, true, true);
        scan_rows.emplace_back(w, r.lam_d, r.P0_tail, r.mu, r.max_im_sigma);
        if (r.P0_tail < p_min) {
            p_min = r.P0_tail;
            idx_min = i;
        }
    }
    std::vector<cd> base1_sig;
    Lattice2DConfig cb1;
    cb1.nk = 32; cb1.n_pos = 48; cb1.xi_corr = xi_2d; cb1.T = T_star; cb1.q_mode = "af";
    cb1.poles_area = {{0.5 * chi0 * w1_s, w1_s}};
    const auto base1 = Lattice2DSolver(cb1).solve(true, nullptr, &base1_sig);
    double w2_lo = 0.0, w2_hi = 0.0;
    bool have_br = false;
    for (std::size_t i = idx_min; i + 1 < scan_rows.size(); ++i) {
        const double d0 = std::get<2>(scan_rows[i]) - base1.P0_tail;
        const double d1 = std::get<2>(scan_rows[i + 1]) - base1.P0_tail;
        if (d0 * d1 <= 0.0) {
            w2_lo = std::get<0>(scan_rows[i]);
            w2_hi = std::get<0>(scan_rows[i + 1]);
            have_br = true;
            break;
        }
    }
    if (!have_br) {
        std::cerr << "ERROR: No 2D P0 crossing found past min index " << idx_min
                  << " (p_min=" << p_min << ", base1=" << base1.P0_tail << ")\n";
        return 1;
    }
    const double w2_s = brent_or_bisect([&](double w) {
        return solve_2d_static(32, 48, T_star, "af", {{chi0, w}}, true, true).P0_tail - base1.P0_tail;
    }, w2_lo, w2_hi, 1e-8, 50);
    const auto base2 = solve_2d_static(32, 48, T_star, "af", {{chi0, w2_s}}, true, true, -1.0, true);

    // Solve Tc2 exactly and Tc1 safely (using fixed cutoff Wc_tc = 12t)
    auto n_for_T = [](double t, double Wc) {
        return std::max<std::size_t>(32, std::min<std::size_t>(96, static_cast<std::size_t>(std::ceil(Wc / (2.0 * kPi * t)))));
    };
    const double Wc_tc = 12.0;
    const double T_lo = 0.010;
    const double lam2_lo = solve_2d_static(32, n_for_T(T_lo, Wc_tc), T_lo, "af", {{chi0, w2_s}}, true, true).lam_d;
    double Tc2_2d = -1.0;
    if (lam2_lo > 1.0 && base2.lam_d < 1.0) {
        Tc2_2d = brent_or_bisect([&](double t) {
            return solve_2d_static(32, n_for_T(t, Wc_tc), t, "af", {{chi0, w2_s}}, true, true).lam_d - 1.0;
        }, T_lo, T_star, 1e-5, 30);
    }
    const double lam1_lo = solve_2d_static(32, n_for_T(T_lo, Wc_tc), T_lo, "af", {{chi0, w1_s}}, true, true).lam_d;
    double Tc1_2d = -1.0;
    if (lam1_lo > 1.0 && base1.lam_d < 1.0) {
        Tc1_2d = brent_or_bisect([&](double t) {
            return solve_2d_static(32, n_for_T(t, Wc_tc), t, "af", {{chi0, w1_s}}, true, true).lam_d - 1.0;
        }, T_lo, T_star, 1e-5, 30);
    }

    // Also compute lambda_d(T) curve across T = 0.015, 0.025, 0.035, 0.045 for both w1_s and w2_s
    std::vector<std::tuple<double, double, double>> T_curve;
    for (double tt : {0.012, 0.018, 0.025, 0.035, 0.045}) {
        const std::size_t nt = n_for_T(tt, Wc_tc);
        const double l1t = solve_2d_static(32, nt, tt, "af", {{chi0, w1_s}}, true, true).lam_d;
        const double l2t = solve_2d_static(32, nt, tt, "af", {{chi0, w2_s}}, true, true).lam_d;
        T_curve.emplace_back(tt, l1t, l2t);
    }

    // Grid & Matsubara convergence sweep at T_star for (w1_s, w2_s)
    struct ConvRow { std::size_t nk, np; double l1, l2, p1, p2; };
    std::vector<ConvRow> conv;
    for (const auto& cfgp : std::vector<std::pair<std::size_t, std::size_t>>{{16, 48}, {32, 32}, {32, 48}, {32, 64}, {64, 48}}) {
        const auto r1 = solve_2d_static(cfgp.first, cfgp.second, T_star, "af", {{chi0, w1_s}}, true, true);
        const auto r2 = solve_2d_static(cfgp.first, cfgp.second, T_star, "af", {{chi0, w2_s}}, true, true);
        conv.push_back({cfgp.first, cfgp.second, r1.lam_d, r2.lam_d, r1.P0_tail, r2.P0_tail});
    }

    // 2D 3-pole fixed-(area, P0_tail) redistributive shift on FULL 2D lattice (Nk=32, N=48, T*=0.045)!
    const double a_tot = 0.65;
    const double wa1 = 0.05, wa2 = 0.50, wa3 = 2.60;
    Lattice2DConfig c_a2;
    c_a2.nk = 32; c_a2.n_pos = 48; c_a2.xi_corr = xi_2d; c_a2.T = T_star; c_a2.q_mode = "af";
    c_a2.poles_area = {{a_tot, wa2}};
    const auto r_a2 = Lattice2DSolver(c_a2).solve(false);
    auto area_p0_resid = [&](double a1) {
        Lattice2DConfig c1;
        c1.nk = 32; c1.n_pos = 48; c1.xi_corr = xi_2d; c1.T = T_star; c1.q_mode = "af";
        c1.poles_area = {{a1, wa1}, {a_tot - a1, wa3}};
        return Lattice2DSolver(c1).solve(false).P0_tail - r_a2.P0_tail;
    };
    const double a1_sol = brent_or_bisect(area_p0_resid, 1e-4 * a_tot, 0.99 * a_tot, 1e-8, 40);
    const double a3_sol = a_tot - a1_sol;
    Lattice2DConfig c_a1;
    c_a1.nk = 32; c_a1.n_pos = 48; c_a1.xi_corr = xi_2d; c_a1.T = T_star; c_a1.q_mode = "af";
    c_a1.poles_area = {{a1_sol, wa1}, {a3_sol, wa3}};
    const auto r_a1 = Lattice2DSolver(c_a1).solve(false);

    // Apples-to-apples controls at (chi0, w1_s, w2_s, T_star):
    const auto ctrl_fm1 = solve_2d_static(32, 48, T_star, "fm", {{chi0, w1_s}}, true, true);
    const auto ctrl_fm2 = solve_2d_static(32, 48, T_star, "fm", {{chi0, w2_s}}, true, true);
    const auto ctrl_ic1 = solve_2d_static(32, 48, T_star, "ic", {{chi0, w1_s}}, true, true);
    const auto ctrl_ic2 = solve_2d_static(32, 48, T_star, "ic", {{chi0, w2_s}}, true, true);
    const auto ctrl_bare1 = solve_2d_static(32, 48, T_star, "af", {{chi0, w1_s}}, false, true);
    const auto ctrl_bare2 = solve_2d_static(32, 48, T_star, "af", {{chi0, w2_s}}, false, true);
    const auto ctrl_fmu1 = solve_2d_static(32, 48, T_star, "af", {{chi0, w1_s}}, true, false, base1.mu);
    const auto ctrl_fmu2 = solve_2d_static(32, 48, T_star, "af", {{chi0, w2_s}}, true, false, base1.mu);

    // 2D functional derivative map d(lam_d)/d(chi''(q,w)) along qx=qy=q*pi via exact SC finite difference!
    const double pert_eps = 1e-4;
    std::vector<double> q_fracs = {0.625, 0.75, 0.875, 1.0};
    std::vector<double> w_fds = {0.03, 0.06, 0.12, 0.24, 0.40, 0.70, 1.20, 2.00};
    struct FdRow { double qf, w, dlam, dp0; };
    std::vector<FdRow> fd_map;
    for (double qf : q_fracs) {
        for (double wf : w_fds) {
            Lattice2DConfig cp;
            cp.nk = 32; cp.n_pos = 48; cp.xi_corr = xi_2d; cp.T = T_star; cp.q_mode = "af";
            cp.poles_area = {{0.5 * chi0 * w1_s, w1_s}};
            cp.pert_eps = pert_eps;
            cp.pert_q_frac = qf;
            cp.pert_omega = wf;
            const auto rp = Lattice2DSolver(cp).solve(false, &base1_sig, nullptr, base1.mu);
            fd_map.push_back({qf, wf, (rp.lam_d - base1.lam_d) / pert_eps, (rp.P0_tail - base1.P0_tail) / pert_eps});
        }
    }

    // Emit clean JSON
    std::cout << "{\n";
    std::cout << "  \"model\": {\"tp\": -0.3, \"target_n\": 0.85, \"xi_corr\": " << xi_2d << ", \"T_star\": " << T_star << ", \"chi0\": " << chi0 << "},\n";
    std::cout << "  \"static_matched_shift\": {\n";
    std::cout << "    \"w1\": " << w1_s << ", \"w2\": " << w2_s << ",\n";
    std::cout << "    \"lam1_Ts\": " << base1.lam_d << ", \"lam2_Ts\": " << base2.lam_d << ",\n";
    std::cout << "    \"lam1_unproj\": " << base1.lam_unproj << ", \"lam2_unproj\": " << base2.lam_unproj << ",\n";
    std::cout << "    \"b1g_err_1\": " << base1.b1g_check << ", \"b1g_err_2\": " << base2.b1g_check << ",\n";
    std::cout << "    \"P0_tail_1\": " << base1.P0_tail << ", \"P0_tail_2\": " << base2.P0_tail << ",\n";
    std::cout << "    \"P0_raw_1\": " << base1.P0_raw << ", \"P0_raw_2\": " << base2.P0_raw << ",\n";
    std::cout << "    \"mu_1\": " << base1.mu << ", \"mu_2\": " << base2.mu << ",\n";
    std::cout << "    \"filling_1\": " << base1.filling << ", \"filling_2\": " << base2.filling << ",\n";
    std::cout << "    \"max_im_sigma_1\": " << base1.max_im_sigma << ", \"max_im_sigma_2\": " << base2.max_im_sigma << ",\n";
    std::cout << "    \"lam1_at_Tlo\": " << lam1_lo << ", \"lam2_at_Tlo\": " << lam2_lo << ", \"T_lo\": " << T_lo << ",\n";
    std::cout << "    \"Tc1\": " << Tc1_2d << ", \"Tc2\": " << Tc2_2d << ", \"Wc_tc\": " << Wc_tc << "\n";
    std::cout << "  },\n";
    std::cout << "  \"T_curve\": [\n";
    for (std::size_t i = 0; i < T_curve.size(); ++i) {
        std::cout << "    {\"T\": " << std::get<0>(T_curve[i]) << ", \"lam1\": " << std::get<1>(T_curve[i])
                  << ", \"lam2\": " << std::get<2>(T_curve[i]) << "}" << (i + 1 < T_curve.size() ? "," : "") << "\n";
    }
    std::cout << "  ],\n";
    std::cout << "  \"omega_scan_Ts\": [\n";
    for (std::size_t i = 0; i < scan_rows.size(); ++i) {
        const auto& r = scan_rows[i];
        std::cout << "    {\"w\": " << std::get<0>(r) << ", \"lam_d\": " << std::get<1>(r)
                  << ", \"P0_tail\": " << std::get<2>(r) << ", \"mu\": " << std::get<3>(r)
                  << ", \"max_im_sigma\": " << std::get<4>(r) << "}" << (i + 1 < scan_rows.size() ? "," : "") << "\n";
    }
    std::cout << "  ],\n";
    std::cout << "  \"convergence\": [\n";
    for (std::size_t i = 0; i < conv.size(); ++i) {
        const auto& c = conv[i];
        std::cout << "    {\"nk\": " << c.nk << ", \"n_pos\": " << c.np << ", \"lam1\": " << c.l1
                  << ", \"lam2\": " << c.l2 << ", \"P0_1\": " << c.p1 << ", \"P0_2\": " << c.p2 << "}"
                  << (i + 1 < conv.size() ? "," : "") << "\n";
    }
    std::cout << "  ],\n";
    std::cout << "  \"area_3pole_2d\": {\n";
    std::cout << "    \"a_tot\": " << a_tot << ", \"wa1\": " << wa1 << ", \"wa2\": " << wa2 << ", \"wa3\": " << wa3 << ",\n";
    std::cout << "    \"a1\": " << a1_sol << ", \"a3\": " << a3_sol << ",\n";
    std::cout << "    \"lam1_Ts\": " << r_a1.lam_d << ", \"lam2_Ts\": " << r_a2.lam_d << ",\n";
    std::cout << "    \"P0_tail_1\": " << r_a1.P0_tail << ", \"P0_tail_2\": " << r_a2.P0_tail << "\n";
    std::cout << "  },\n";
    std::cout << "  \"controls\": {\n";
    std::cout << "    \"fm\": {\"lam1\": " << ctrl_fm1.lam_d << ", \"lam2\": " << ctrl_fm2.lam_d
              << ", \"P0_1\": " << ctrl_fm1.P0_tail << ", \"P0_2\": " << ctrl_fm2.P0_tail << "},\n";
    std::cout << "    \"ic\": {\"lam1\": " << ctrl_ic1.lam_d << ", \"lam2\": " << ctrl_ic2.lam_d
              << ", \"P0_1\": " << ctrl_ic1.P0_tail << ", \"P0_2\": " << ctrl_ic2.P0_tail << "},\n";
    std::cout << "    \"bare_G0\": {\"lam1\": " << ctrl_bare1.lam_d << ", \"lam2\": " << ctrl_bare2.lam_d
              << ", \"P0_1\": " << ctrl_bare1.P0_tail << ", \"P0_2\": " << ctrl_bare2.P0_tail << "},\n";
    std::cout << "    \"fixed_mu\": {\"lam1\": " << ctrl_fmu1.lam_d << ", \"lam2\": " << ctrl_fmu2.lam_d
              << ", \"P0_1\": " << ctrl_fmu1.P0_tail << ", \"P0_2\": " << ctrl_fmu2.P0_tail << "}\n";
    std::cout << "  },\n";
    std::cout << "  \"fd_map_qq\": [\n";
    for (std::size_t i = 0; i < fd_map.size(); ++i) {
        const auto& f = fd_map[i];
        std::cout << "    {\"q_over_pi\": " << f.qf << ", \"w\": " << f.w << ", \"w_over_T\": " << (f.w / T_star)
                  << ", \"dlam_dchi\": " << f.dlam << ", \"dP0_dchi\": " << f.dp0 << "}"
                  << (i + 1 < fd_map.size() ? "," : "") << "\n";
    }
    std::cout << "  ]\n";
    std::cout << "}\n";
    return 0;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Usage: eliashberg_2d --crosscheck | --lattice2d\n";
        return 2;
    }
    const std::string mode = argv[1];
    if (mode == "--crosscheck") return run_crosscheck();
    if (mode == "--lattice2d") return run_lattice2d();
    std::cerr << "Unknown mode: " << mode << "\n";
    return 2;
}
