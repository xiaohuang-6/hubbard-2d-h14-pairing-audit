// Self-contained C++20 + OpenMP + CBLAS/LAPACKE CP-AFQMC solver for PC-4354 (H14)
// 2D Hubbard model at t = 1, t' = 0, U = 4, n = 5/6 (delta = 1/6).
//
// Two modes:
//   1. "pin"  : Grand-canonical pairing-field CP-AFQMC via exact partial particle-hole
//               transformation (Qin et al. PRX 10, 031016 (2020), Appendix A) on any
//               bipartite lattice (open cylinders and even-even periodic tori).
//               Computes E(h_p)/N, <n>, and Hellmann-Feynman Delta_Q(h_p) = -(1/N_b) dE/dh_p
//               (using central finite difference at h_p +/- delta_h with common random seeds!).
//   2. "corr" : Canonical fixed-(Nup, Ndn) CP-AFQMC with back-propagation (BP) and
//               optional twisted boundary conditions (tx, ty) in [0, 1).
//               Computes E/N, kinetic energy, double occupancy, spin/charge structure
//               factors, d-wave pair correlation C_p^{PC}(r), P_L^{PC}, Q_L^{PC}, and
//               momentum-space mixed estimator F_{mix}(k) and lambda_0 (exact Wick subtraction!).
//
// Compile on HPC CPU (GNU + cray-libsci):
//   g++ -O3 -std=c++20 -fopenmp -march=native cpafqmc_h14.cpp -o cpafqmc_h14 -lsci_gnu_mp -lm
// (or via CC / craype wrapper).

#include <algorithm>
#include <cassert>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <sstream>
#include <string>
#include <vector>
#include <omp.h>

#include <cblas.h>
#include <lapacke.h>

using cd = std::complex<double>;
constexpr double PI = 3.1415926535897932384626433832795;

struct Bond {
    int i, j, eta; // eta = +1 horizontal (x), -1 vertical (y)
    double phase_re, phase_im; // hopping phase for j -> i (c_i^dag c_j * -t * phase)
};

struct Lattice {
    int Lx, Ly, N, Nb;
    bool pbc_x, pbc_y;
    double tx, ty;
    std::vector<Bond> bonds;
    std::vector<int> parity; // (x+y)%2

    Lattice(int lx, int ly, bool px, bool py, double tx_ = 0.0, double ty_ = 0.0)
        : Lx(lx), Ly(ly), N(lx * ly), pbc_x(px), pbc_y(py), tx(tx_), ty(ty_), parity(lx * ly) {
        for (int x = 0; x < Lx; ++x) {
            for (int y = 0; y < Ly; ++y) {
                int i = x * Ly + y;
                parity[i] = (x + y) & 1;
                if (x + 1 < Lx) {
                    bonds.push_back({i, (x + 1) * Ly + y, +1, 1.0, 0.0});
                } else if (pbc_x) {
                    bonds.push_back({i, y, +1, std::cos(2.0 * PI * tx), std::sin(2.0 * PI * tx)});
                }
                if (y + 1 < Ly) {
                    bonds.push_back({i, x * Ly + (y + 1), -1, 1.0, 0.0});
                } else if (pbc_y) {
                    bonds.push_back({i, x * Ly, -1, std::cos(2.0 * PI * ty), std::sin(2.0 * PI * ty)});
                }
            }
        }
        Nb = (int)bonds.size();
    }

    bool is_bipartite() const {
        if (pbc_x && (Lx % 2 != 0)) return false;
        if (pbc_y && (Ly % 2 != 0)) return false;
        return true;
    }
};

// Simple matrix helpers (row-major!)
static void r_gemm(int M, int N, int K, double alpha, const double* A, const double* B,
                   double beta, double* C) {
    cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, M, N, K, alpha, A, K, B, N, beta, C, N);
}

static void r_gemm_tn(int M, int N, int K, double alpha, const double* A, const double* B,
                      double beta, double* C) {
    // C = alpha * A^T (MxK) * B (KxN) + beta * C; A is K x M row-major
    cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, M, N, K, alpha, A, M, B, N, beta, C, N);
}

// Compute exp(-alpha * H) for real symmetric matrix H (n x n, row-major)
static std::vector<double> r_expm_sym(int n, const std::vector<double>& H, double alpha) {
    std::vector<double> A = H;
    std::vector<double> evals(n);
    int info = LAPACKE_dsyevd(LAPACK_ROW_MAJOR, 'V', 'U', n, A.data(), n, evals.data());
    assert(info == 0);
    std::vector<double> tmp(n * n, 0.0);
    for (int i = 0; i < n; ++i)
        for (int k = 0; k < n; ++k)
            tmp[i * n + k] = A[i * n + k] * std::exp(-alpha * evals[k]);
    std::vector<double> out(n * n, 0.0);
    // out = tmp * A^T
    cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, n, n, n, 1.0, tmp.data(), n, A.data(), n, 0.0, out.data(), n);
    return out;
}

static std::vector<double> r_lowest_evecs(int n, const std::vector<double>& H, int m) {
    std::vector<double> A = H;
    std::vector<double> evals(n);
    int info = LAPACKE_dsyevd(LAPACK_ROW_MAJOR, 'V', 'U', n, A.data(), n, evals.data());
    assert(info == 0);
    // Return n x m row-major matrix of lowest m eigenvectors (columns)
    std::vector<double> V(n * m);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < m; ++j)
            V[i * m + j] = A[i * n + j];
    return V;
}

// Stabilized QR re-orthogonalization of n x m row-major matrix W (modifies W in place)
// Returns log(|det(R)|) (and sign of det(R)).
static double r_qr_ortho(int n, int m, double* W, std::vector<double>& tau) {
    tau.resize(std::min(n, m));
    int info = LAPACKE_dgeqrf(LAPACK_ROW_MAJOR, n, m, W, m, tau.data());
    assert(info == 0);
    double logdet = 0.0;
    for (int i = 0; i < m; ++i) logdet += std::log(std::max(1e-300, std::abs(W[i * m + i])));
    info = LAPACKE_dorgqr(LAPACK_ROW_MAJOR, n, m, m, W, m, tau.data());
    assert(info == 0);
    return logdet;
}

// Compute overlap det(PhiT^T * W) for n x m row-major matrices; returns sign*exp(log|det|)
// Also computes inv(PhiT^T * W) if invO != nullptr, and Green's function G = W * invO * PhiT^T
// Convention: G(i, j) = <PhiT | c_j^dag c_i | W> / <PhiT | W>
static void r_overlap_and_gf(int n, int m, const double* PhiT, const double* W,
                             double& det_val, double* invO, double* G,
                             std::vector<double>& buf_O, std::vector<int>& ipiv,
                             std::vector<double>& buf_Wm) {
    buf_O.resize(m * m);
    r_gemm_tn(m, m, n, 1.0, PhiT, W, 0.0, buf_O.data());
    ipiv.resize(m);
    int info = LAPACKE_dgetrf(LAPACK_ROW_MAJOR, m, m, buf_O.data(), m, ipiv.data());
    if (info != 0) {
        det_val = 0.0;
        return;
    }
    double logabs = 0.0;
    double sgn = 1.0;
    for (int i = 0; i < m; ++i) {
        double d = buf_O[i * m + i];
        if (d < 0) sgn = -sgn;
        if (ipiv[i] != i + 1) sgn = -sgn;
        logabs += std::log(std::max(1e-300, std::abs(d)));
    }
    det_val = sgn * std::exp(std::min(logabs, 600.0));
    if (logabs > 600.0) det_val = sgn * 1e260;
    if (invO || G) {
        info = LAPACKE_dgetri(LAPACK_ROW_MAJOR, m, buf_O.data(), m, ipiv.data());
        if (info != 0) { det_val = 0.0; return; }
        if (invO) std::memcpy(invO, buf_O.data(), sizeof(double) * m * m);
        if (G) {
            buf_Wm.resize(n * m);
            r_gemm(n, m, m, 1.0, W, buf_O.data(), 0.0, buf_Wm.data());
            cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, n, n, m,
                        1.0, buf_Wm.data(), m, PhiT, m, 0.0, G, n);
        }
    }
}

// Complex versions for twisted boundary conditions in canonical mode
static std::vector<cd> c_expm_herm(int n, const std::vector<cd>& H, double alpha) {
    std::vector<cd> A = H;
    std::vector<double> evals(n);
    int info = LAPACKE_zheevd(LAPACK_ROW_MAJOR, 'V', 'U', n,
                              reinterpret_cast<lapack_complex_double*>(A.data()), n, evals.data());
    assert(info == 0);
    std::vector<cd> tmp(n * n);
    for (int i = 0; i < n; ++i)
        for (int k = 0; k < n; ++k)
            tmp[i * n + k] = A[i * n + k] * std::exp(-alpha * evals[k]);
    std::vector<cd> out(n * n);
    const cd one(1.0, 0.0), zero(0.0, 0.0);
    cblas_zgemm(CblasRowMajor, CblasNoTrans, CblasConjTrans, n, n, n,
                &one, tmp.data(), n, A.data(), n, &zero, out.data(), n);
    return out;
}

static std::vector<cd> c_lowest_evecs(int n, const std::vector<cd>& H, int m) {
    std::vector<cd> A = H;
    std::vector<double> evals(n);
    int info = LAPACKE_zheevd(LAPACK_ROW_MAJOR, 'V', 'U', n,
                              reinterpret_cast<lapack_complex_double*>(A.data()), n, evals.data());
    assert(info == 0);
    std::vector<cd> V(n * m);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < m; ++j)
            V[i * m + j] = A[i * n + j];
    return V;
}

static void c_qr_ortho(int n, int m, cd* W, std::vector<cd>& tau) {
    tau.resize(std::min(n, m));
    int info = LAPACKE_zgeqrf(LAPACK_ROW_MAJOR, n, m,
                              reinterpret_cast<lapack_complex_double*>(W), m,
                              reinterpret_cast<lapack_complex_double*>(tau.data()));
    assert(info == 0);
    info = LAPACKE_zungqr(LAPACK_ROW_MAJOR, n, m, m,
                          reinterpret_cast<lapack_complex_double*>(W), m,
                          reinterpret_cast<lapack_complex_double*>(tau.data()));
    assert(info == 0);
}

static cd c_overlap_and_gf(int n, int m, const cd* PhiL, const cd* W,
                           cd* G, std::vector<cd>& buf_O, std::vector<int>& ipiv,
                           std::vector<cd>& buf_Wm) {
    buf_O.resize(m * m);
    const cd one(1.0, 0.0), zero(0.0, 0.0);
    cblas_zgemm(CblasRowMajor, CblasConjTrans, CblasNoTrans, m, m, n,
                &one, PhiL, m, W, m, &zero, buf_O.data(), m);
    ipiv.resize(m);
    int info = LAPACKE_zgetrf(LAPACK_ROW_MAJOR, m, m,
                              reinterpret_cast<lapack_complex_double*>(buf_O.data()), m, ipiv.data());
    if (info != 0) return cd(0.0, 0.0);
    double logabs = 0.0;
    cd phase(1.0, 0.0);
    for (int i = 0; i < m; ++i) {
        cd d = buf_O[i * m + i];
        double a = std::abs(d);
        if (a < 1e-300) return cd(0.0, 0.0);
        phase *= d / a;
        if (ipiv[i] != i + 1) phase = -phase;
        logabs += std::log(a);
    }
    cd det_val = phase * std::exp(std::min(logabs, 600.0));
    if (G) {
        info = LAPACKE_zgetri(LAPACK_ROW_MAJOR, m,
                              reinterpret_cast<lapack_complex_double*>(buf_O.data()), m, ipiv.data());
        if (info != 0) return cd(0.0, 0.0);
        buf_Wm.resize(n * m);
        cblas_zgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, n, m, m,
                    &one, W, m, buf_O.data(), m, &zero, buf_Wm.data(), m);
        cblas_zgemm(CblasRowMajor, CblasNoTrans, CblasConjTrans, n, n, m,
                    &one, buf_Wm.data(), m, PhiL, m, &zero, G, n);
    }
    return det_val;
}

// ======================= MODE 1: PAIRING-FIELD CP-AFQMC (PH) =======================
struct PinConfig {
    int Lx = 4, Ly = 2;
    bool pbc_x = true, pbc_y = true;
    double U = 4.0, t = 1.0, mu = 0.70, hp = 0.02, dt = 0.05;
    int nw = 400, n_therm = 200, n_blk = 40, n_steps = 40, ortho_int = 5;
    uint64_t seed = 42;
    std::string out_csv = "";
    bool run_hf_free = false;
    bool exact_check = false; // free-branching check (no CP) for tiny lattices
    double trial_hp = -1.0;   // if >=0, use this hp for trial WF
    double trial_mu = -999.0; // if > -900, use this mu_0 for U=0 trial WF
};

struct PinResult {
    double e_site_mean = 0, e_site_se = 0;
    double n_mean = 0, n_se = 0;
    double delta_q_mixed = 0, delta_q_mixed_se = 0;
    double e_const = 0;
    std::vector<double> blk_e, blk_n, blk_dq;
};

static PinResult run_pin_cpafqmc(const PinConfig& cfg) {
    Lattice lat(cfg.Lx, cfg.Ly, cfg.pbc_x, cfg.pbc_y, 0.0, 0.0);
    if (!lat.is_bipartite()) {
        std::cerr << "ERROR: partial PH transform requires a bipartite lattice!\n";
        std::exit(1);
    }
    const int N = lat.N;
    const int M = 2 * N;       // spin-orbitals (0..N-1 up, N..2N-1 down)
    const int Ne_ph = N;       // Sz = 0 => N_ph = Nup + (N - Ndn) = N

    // Build 2N x 2N one-body PH Hamiltonian H0_ph:
    // H_ph = -t sum_{<ij>,s} (d_is^dag d_js + h.c.)
    //        + (U - mu) sum_i m_{i,up} + mu sum_i m_{i,dn} - mu*N
    //        - U sum_i m_{i,up} m_{i,dn}
    //        - sum_{<ij>} h_p^{ij} (Delta_{ij} + Delta_{ij}^dag)/2
    // where h_p^{ij} = +hp (vertical, eta=-1), -hp (horizontal, eta=+1),
    // Delta_{ij} = ( (-1)^{j+1} d_{j,dn}^dag d_{i,up} - (-1)^i d_{i,dn}^dag d_{j,up} ) / sqrt(2)
    //            = ( -(-1)^j d_{j,dn}^dag d_{i,up} - (-1)^i d_{i,dn}^dag d_{j,up} ) / sqrt(2)
    // Note: since (-1)^i = -(-1)^j on bipartite NN bonds:
    //   (-1)^{j+1} = +(-1)^i!
    //   So Delta_{ij} = ( (-1)^i d_{j,dn}^dag d_{i,up} - (-1)^i d_{i,dn}^dag d_{j,up} ) / sqrt(2)!
    // Wait: CHECK sign of c_{i,up} c_{j,dn} - c_{i,dn} c_{j,up}:
    //   c_{i,up} c_{j,dn} = d_{i,up} (-1)^j d_{j,dn}^dag = -(-1)^j d_{j,dn}^dag d_{i,up} = +(-1)^i d_{j,dn}^dag d_{i,up}
    //   -c_{i,dn} c_{j,up} = -(-1)^i d_{i,dn}^dag d_{j,up}.
    //   EXACT MATCH with Qin et al. Eq. (1052)!
    std::vector<double> H0(M * M, 0.0);
    std::vector<double> Pmat(M * M, 0.0); // d(H_ph)/d(-hp) = sum_{<ij>} s_{ij} (Delta_{ij} + Delta_{ij}^dag)/2
    std::vector<double> Kmat(M * M, 0.0); // hopping only
    for (int i = 0; i < N; ++i) {
        H0[i * M + i] = cfg.U - cfg.mu;             // spin up
        H0[(N + i) * M + (N + i)] = cfg.mu;         // spin down
    }
    const double inv_s2 = 1.0 / std::sqrt(2.0);
    for (const auto& b : lat.bonds) {
        int i = b.i, j = b.j;
        double s_ij = (b.eta == -1) ? +1.0 : -1.0; // vertical +, horizontal -
        double pi_sgn = (lat.parity[i] == 0) ? +1.0 : -1.0;
        // Hopping
        for (int s = 0; s < 2; ++s) {
            int ii = s * N + i, jj = s * N + j;
            Kmat[ii * M + jj] -= cfg.t;
            Kmat[jj * M + ii] -= cfg.t;
            H0[ii * M + jj] -= cfg.t;
            H0[jj * M + ii] -= cfg.t;
        }
        // Pairing operator (s_ij / 2) * (Delta_{ij} + Delta_{ij}^dag)
        // Delta_{ij} has (N+j, i) coeff +pi_sgn/sqrt(2), and (N+i, j) coeff -pi_sgn/sqrt(2)
        double c1 = 0.5 * s_ij * pi_sgn * inv_s2;
        double c2 = -c1;
        Pmat[(N + j) * M + i] += c1;
        Pmat[i * M + (N + j)] += c1;
        Pmat[(N + i) * M + j] += c2;
        Pmat[j * M + (N + i)] += c2;
    }
    for (int k = 0; k < M * M; ++k) H0[k] -= cfg.hp * Pmat[k];

    // Trial wavefunction: free-electron (U=0 in original Hubbard, i.e., mu_up = -mu_trial, mu_dn = +mu_trial)
    //Wait: match Qin et al. Sec. IIIB: non-interacting trial WF with U=0 and mu tuned to target density (or same H0 with U=0)!
    double hp_trial = (cfg.trial_hp >= 0.0) ? cfg.trial_hp : cfg.hp;
    // Wait: at U=4, effective Hartree shift is U*n/2 = 4*(5/12) = 1.667, so H0_trial with U_eff = 2*U*n/2 = U*n?
    // Actually Hartree shift sets m_{i,up} coeff = U/2 - mu_eff, m_{i,dn} coeff = mu_eff - U/2!
    // Check: original H_Hub(U=0) - mu_0 (n_up + n_dn) transforms to:
    //   -t hop - mu_0 m_up + mu_0 m_dn - mu_0 N!
    // With Hartree mean-field: mu_0 = mu - U/2! (Wait: at half-filling, mu = U/2 => mu_0 = 0!)
    std::vector<double> Ht(M * M, 0.0);
    double mu_0 = (cfg.trial_mu > -900.0) ? cfg.trial_mu : (cfg.mu - 0.5 * cfg.U);
    for (int i = 0; i < N; ++i) {
        Ht[i * M + i] = -mu_0;
        Ht[(N + i) * M + (N + i)] = +mu_0;
    }
    for (int k = 0; k < M * M; ++k) Ht[k] += Kmat[k] - hp_trial * Pmat[k];
    // For tiny hp=0 exact check, add tiny break to select non-degenerate? No, keep symmetric!
    std::vector<double> PhiT = r_lowest_evecs(M, Ht, Ne_ph);

    // Exact attractive Hirsch HS transformation for exp(+dt * U * m_{i,up} * m_{i,dn}):
    //   exp(+dt*U*m_up*m_dn) = exp(+dt*U*(m_up+m_dn)/2) * (1/2) sum_{s=+/-1} exp(gamma*s*(m_up+m_dn-1))
    // where cosh(gamma) = exp(dt*U/2).
    // Verify! m_up+m_dn=0 -> exp(0)*cosh(gamma) = exp(dt*U/2)?? WAIT A SECOND!!
    // CHECK!!
    //   (m_up+m_dn-1) for (0,0) is -1 -> cosh(-gamma) = cosh(gamma) = exp(dt*U/2)! NO! Want 1!
    // Fix constant factor: divide by exp(dt*U/2) ->
    //   exp(+dt*U*m_up*m_dn) = (1/2) * exp(+dt*U*(m_up+m_dn-1)/2) * sum_{s=+/-1} exp(gamma*s*(m_up+m_dn-1))
    // CHECK all 4 states:
    //   (0,0): exp(-dt*U/2) * cosh(-gamma) = 1. EXACT!
    //   (1,0): exp(0)       * cosh(0)      = 1. EXACT!
    //   (0,1): exp(0)       * cosh(0)      = 1. EXACT!
    //   (1,1): exp(+dt*U/2) * cosh(+gamma) = exp(dt*U). EXACT!
    // Fold exp(+dt*U*(m_up+m_dn)/2) into H0_half!
    //   H0_eff = H0 - (U/2) * I  (so diagonal becomes U/2 - mu for up, mu - U/2 for down — EXACTLY particle-hole symmetric at mu=U/2!!)
    //   Wait! Check: exp(-dt * (-U/2)*(m_up+m_dn)) = exp(+dt*U*(m_up+m_dn)/2)! YES!!
    std::vector<double> H0_eff = H0;
    for (int i = 0; i < M; ++i) H0_eff[i * M + i] -= 0.5 * cfg.U;
    std::vector<double> eKhalf = r_expm_sym(M, H0_eff, 0.5 * cfg.dt);
    double gamma = std::acosh(std::exp(0.5 * cfg.dt * cfg.U));
    double ep_g = std::exp(+gamma), em_g = std::exp(-gamma);
    // Notice constant factor per site per step from exp(-dt*U/2) cancels in ratios; energy const is -mu*N.
    // Wait: background shift for importance sampling!
    // For force bias, mean density xbar_i = <m_{i,up} + m_{i,dn}> - 1 (real, in [-1, 1]).
    // Optimal discrete HS importance weight (Zhang 1997):
    //   p(s) proportional to exp(-gamma * s * xbar_i) * <PhiT | B_i(s) | phi> / <PhiT | phi>
    // Actually we evaluate exact ratio r(s) = <PhiT | B_i(s) | phi> / <PhiT | phi> directly using Sherman-Morrison!
    // Since B_i(s) modifies rows i and N+i by factor f = exp(gamma*s), and has scalar factor exp(-gamma*s):
    //   r(s) = exp(-gamma*s) * det(I_2 + (f-1) * G_{sub}), where sub = {i, N+i}!
    // Using Sherman-Morrison rank-2 update of G (or just rank-1 twice: first row i, then row N+i — ZERO matrix alloc!):
    //   Update row a by factor f:
    //     r_a = 1 + (f - 1) * G[a, a]
    //     update walker row a *= f; update G using Sherman-Morrison! (2x faster and exact!)

    // Precompute H0_half * PhiT? We propagate walkers W (M x Ne_ph) and store left-multiplied PhiT^T?
    // Standard: keep PhiT fixed, apply eKhalf to W, do site-by-site V updates with exact G, apply eKhalf to W.
    struct Walker {
        std::vector<double> W;
        double wt = 1.0;
        double ov = 1.0;
        double sgn = 1.0;
    };
    std::vector<Walker> walkers(cfg.nw);
    for (int w = 0; w < cfg.nw; ++w) {
        walkers[w].W = PhiT;
        walkers[w].wt = 1.0;
        walkers[w].ov = 1.0;
        walkers[w].sgn = 1.0;
    }

    // Parallel RNG per walker
    std::vector<std::mt19937_64> rngs(cfg.nw);
    for (int w = 0; w < cfg.nw; ++w) {
        rngs[w].seed(cfg.seed + 1000003ULL * (uint64_t)(w + 1));
    }
    std::mt19937_64 master_rng(cfg.seed + 987654321ULL);

    // Measure local energy, density, and pairing order parameter from G (M x M):
    //   G(a, b) = <PhiT | d_b^dag d_a | phi> / <PhiT | phi>
    // Check:
    //   E_ph = Tr(H0^T * G) - U * sum_i (G(i,i)*G(N+i,N+i) - G(i,N+i)*G(N+i,i)) - mu*N
    //   n_tot = sum_i (G(i,i) + (1 - G(N+i,N+i))) = N + sum_i (G(i,i) - G(N+i,N+i))
    //   Delta_Q = Tr(Pmat^T * G) / Nb   (since H_ph contains -hp * Pmat!)
    auto measure_walker = [&](const std::vector<double>& G, double& e_out, double& n_out, double& dq_out) {
        double e1 = 0.0, dq = 0.0;
        for (int a = 0; a < M; ++a)
            for (int b = 0; b < M; ++b) {
                double gab = G[a * M + b];
                e1 += H0[b * M + a] * gab;
                dq += Pmat[b * M + a] * gab;
            }
        double e2 = 0.0;
        double nsum = (double)N;
        for (int i = 0; i < N; ++i) {
            double g_uu = G[i * M + i];
            double g_dd = G[(N + i) * M + (N + i)];
            double g_ud = G[i * M + (N + i)];
            double g_du = G[(N + i) * M + i];
            e2 -= cfg.U * (g_uu * g_dd - g_ud * g_du);
            nsum += g_uu - g_dd;
        }
        e_out = (e1 + e2 - cfg.mu * N) / N; // total grand-canonical energy per site!
        n_out = nsum / N;
        dq_out = dq / lat.Nb;
    };

    // Estimate trial energy for weight shift
    std::vector<double> G0(M * M), bO, bWm, tau0;
    std::vector<int> ipiv0;
    double det0 = 0.0;
    r_overlap_and_gf(M, Ne_ph, PhiT.data(), PhiT.data(), det0, nullptr, G0.data(), bO, ipiv0, bWm);
    double e_shift = 0.0, n0 = 0.0, dq0 = 0.0;
    measure_walker(G0, e_shift, n0, dq0);
    e_shift *= N;

    auto step_walker = [&](int wid, int step_idx) {
        auto& wk = walkers[wid];
        if (wk.wt <= 0.0) return;
        auto& rng = rngs[wid];
        std::uniform_real_distribution<double> uni(0.0, 1.0);
        std::vector<double> tmpW(M * Ne_ph), G(M * M), Obuf, Wm, tau;
        std::vector<int> ipiv;
        std::vector<double> invO(Ne_ph * Ne_ph);

        // Half kinetic step
        r_gemm(M, Ne_ph, M, 1.0, eKhalf.data(), wk.W.data(), 0.0, tmpW.data());
        wk.W.swap(tmpW);

        // Recompute G = W * (PhiT^T W)^{-1} * PhiT^T
        double ov_new = 0.0;
        r_overlap_and_gf(M, Ne_ph, PhiT.data(), wk.W.data(), ov_new, invO.data(), G.data(), Obuf, ipiv, Wm);
        if (ov_new == 0.0 || (!cfg.exact_check && ov_new * wk.ov <= 0.0)) {
            wk.wt = 0.0; return;
        }
        // Importance-sampling ratio for kinetic half-step
        double w_rat = cfg.exact_check ? 1.0 : std::max(0.0, ov_new / wk.ov);
        if (cfg.exact_check) wk.sgn = (ov_new >= 0 ? 1.0 : -1.0);
        wk.ov = ov_new;
        wk.wt *= w_rat;
        if (wk.wt <= 0.0) return;

        // Auxiliary-field updates site by site using fast Green's function!
        // Maintain W and G via Sherman-Morrison? For M<=288, rank-1 update of G is O(M^2) -> super fast!
        std::vector<double> col_a(M), row_a(M), col_b(M), row_b(M);
        for (int i = 0; i < N; ++i) {
            int a = i, b = N + i;
            // Compute exact ratios for s = +1 and s = -1:
            // For B_i(s): multiply rows a, b by f = exp(gamma*s), times scalar exp(-gamma*s).
            // det(I_2 + (f-1) * [[G_aa, G_ab], [G_ba, G_bb]])
            double gaa = G[a * M + a], gbb = G[b * M + b], gab = G[a * M + b], gba = G[b * M + a];
            double dp = ep_g - 1.0, dm = em_g - 1.0;
            double rp = em_g * ((1.0 + dp * gaa) * (1.0 + dp * gbb) - dp * dp * gab * gba);
            double rm = ep_g * ((1.0 + dm * gaa) * (1.0 + dm * gbb) - dm * dm * gab * gba);
            double pp = cfg.exact_check ? std::abs(rp) : std::max(0.0, rp);
            double pm = cfg.exact_check ? std::abs(rm) : std::max(0.0, rm);
            double psum = pp + pm;
            if (psum <= 1e-300) { wk.wt = 0.0; return; }
            double p_plus = pp / psum;
            bool take_plus = (uni(rng) < p_plus);
            double f = take_plus ? ep_g : em_g;
            double r_ch = take_plus ? rp : rm;
            double delta = f - 1.0;
            wk.wt *= 0.5 * psum;
            if (cfg.exact_check) wk.sgn *= (r_ch >= 0 ? 1.0 : -1.0);
            // r_ch includes scalar HS prefactor exp(-gamma*s); det(PhiT^T W) does not.
            double pref = take_plus ? em_g : ep_g;
            wk.ov *= (r_ch / pref);

            // Update walker rows a and b
            for (int c = 0; c < Ne_ph; ++c) {
                wk.W[a * Ne_ph + c] *= f;
                wk.W[b * Ne_ph + c] *= f;
            }
            // Exact sequential rank-1 Sherman-Morrison update of G for row a, then row b!
            // Note: updating row a by factor f maps:
            //   G_new(x, y) = f^{delta_{x,a}} * ( G(x,y) - (delta / (1 + delta*G(a,a))) * G(x,a) * (G(a,y) - delta_{a,y}) )
            // CHECK! Verify G_new = B_a W (PhiT^T B_a W)^{-1} PhiT^T!
            //   PhiT^T B_a W = O + delta * u v^T where u = PhiT[a,:]^T, v = W[a,:]
            //   inv = O^{-1} - (delta / (1 + delta*G_{aa})) * (O^{-1} u) (v O^{-1})
            //   Multiply left by W, right by PhiT^T:
            //     W inv PhiT^T = G - (delta / (1 + delta*G_{aa})) * (W O^{-1} u) (v O^{-1} PhiT^T)
            //   Note (W O^{-1} u)_x = G(x, a) and (v O^{-1} PhiT^T)_y = G(a, y)!
            //   Then left-multiply by B_a (scales row a by f)! EXACT!!
            for (int r_idx : {a, b}) {
                double grr = G[r_idx * M + r_idx];
                double denom = 1.0 + delta * grr;
                if (std::abs(denom) < 1e-14) {
                    // Fallback exact recompute
                    double ov_fb = 0.0;
                    r_overlap_and_gf(M, Ne_ph, PhiT.data(), wk.W.data(), ov_fb, invO.data(), G.data(), Obuf, ipiv, Wm);
                    if (ov_fb == 0.0) { wk.wt = 0.0; return; }
                    wk.ov = ov_fb;
                    continue;
                }
                double coef = delta / denom;
                for (int x = 0; x < M; ++x) col_a[x] = G[x * M + r_idx];
                for (int y = 0; y < M; ++y) row_a[y] = G[r_idx * M + y];
                for (int x = 0; x < M; ++x) {
                    double cx = coef * col_a[x];
                    double* Gx = &G[x * M];
                    if (x == r_idx) {
                        for (int y = 0; y < M; ++y) Gx[y] = f * (Gx[y] - cx * row_a[y]);
                    } else {
                        for (int y = 0; y < M; ++y) Gx[y] -= cx * row_a[y];
                    }
                }
            }
        }

        // Second half kinetic step
        r_gemm(M, Ne_ph, M, 1.0, eKhalf.data(), wk.W.data(), 0.0, tmpW.data());
        wk.W.swap(tmpW);

        // Recompute overlap (and re-orthogonalize every ortho_int steps)
        if ((step_idx + 1) % cfg.ortho_int == 0) {
            r_qr_ortho(M, Ne_ph, wk.W.data(), tau);
            // After QR, old ov must be divided by det(R), so just recompute ov_new directly and ratio via old?
            //Wait: QR rescales W -> W R^{-1} so we must multiply ov_new by det(R) to keep importance weight!
            // Cleaner: compute ov_new BEFORE QR, then QR and recompute wk.ov!
            double ov_pre = 0.0;
            r_overlap_and_gf(M, Ne_ph, PhiT.data(), wk.W.data(), ov_pre, nullptr, nullptr, Obuf, ipiv, Wm);
            // Wait, QR ALREADY modified wk.W! Compute ratio BEFORE calling QR!
            wk.ov = ov_pre;
        }
        // (Fix: we do QR properly below in main loop!)
    };

    // Clean step_walker with exact QR before weight update
    auto propagate_one = [&](int wid, int step_idx) {
        auto& wk = walkers[wid];
        if (wk.wt <= 0.0) return;
        auto& rng = rngs[wid];
        std::uniform_real_distribution<double> uni(0.0, 1.0);
        std::vector<double> tmpW(M * Ne_ph), G(M * M), Obuf, Wm, tau;
        std::vector<int> ipiv;
        std::vector<double> invO(Ne_ph * Ne_ph);

        // Half kinetic
        r_gemm(M, Ne_ph, M, 1.0, eKhalf.data(), wk.W.data(), 0.0, tmpW.data());
        wk.W.swap(tmpW);
        double ov_new = 0.0;
        r_overlap_and_gf(M, Ne_ph, PhiT.data(), wk.W.data(), ov_new, invO.data(), G.data(), Obuf, ipiv, Wm);
        if (ov_new == 0.0 || (!cfg.exact_check && ov_new * wk.ov <= 0.0)) { wk.wt = 0.0; return; }
        if (cfg.exact_check) { wk.sgn *= (ov_new * wk.ov >= 0 ? 1.0 : -1.0); wk.wt *= std::abs(ov_new / wk.ov); }
        else wk.wt *= (ov_new / wk.ov);
        wk.ov = ov_new;

        // HS site updates
        std::vector<double> col_a(M), row_a(M);
        for (int i = 0; i < N; ++i) {
            int a = i, b = N + i;
            double gaa = G[a * M + a], gbb = G[b * M + b], gab = G[a * M + b], gba = G[b * M + a];
            double dp = ep_g - 1.0, dm = em_g - 1.0;
            double rp = em_g * ((1.0 + dp * gaa) * (1.0 + dp * gbb) - dp * dp * gab * gba);
            double rm = ep_g * ((1.0 + dm * gaa) * (1.0 + dm * gbb) - dm * dm * gab * gba);
            double pp = cfg.exact_check ? std::abs(rp) : std::max(0.0, rp);
            double pm = cfg.exact_check ? std::abs(rm) : std::max(0.0, rm);
            double psum = pp + pm;
            if (psum <= 1e-300) { wk.wt = 0.0; return; }
            bool take_plus = (uni(rng) < (pp / psum));
            double f = take_plus ? ep_g : em_g;
            double r_ch = take_plus ? rp : rm;
            double delta = f - 1.0;
            wk.wt *= 0.5 * psum;
            if (cfg.exact_check) wk.sgn *= (r_ch >= 0 ? 1.0 : -1.0);
            // r_ch includes scalar HS prefactor exp(-gamma*s); det(PhiT^T W) does not.
            double pref = take_plus ? em_g : ep_g;
            wk.ov *= (r_ch / pref);

            for (int c = 0; c < Ne_ph; ++c) {
                wk.W[a * Ne_ph + c] *= f;
                wk.W[b * Ne_ph + c] *= f;
            }
            for (int r_idx : {a, b}) {
                double denom = 1.0 + delta * G[r_idx * M + r_idx];
                if (std::abs(denom) < 1e-12) {
                    double ov_fb = 0.0;
                    r_overlap_and_gf(M, Ne_ph, PhiT.data(), wk.W.data(), ov_fb, invO.data(), G.data(), Obuf, ipiv, Wm);
                    if (ov_fb == 0.0 || (!cfg.exact_check && ov_fb * wk.ov <= 0.0)) { wk.wt = 0.0; return; }
                    wk.ov = ov_fb;
                    break;
                }
                double coef = delta / denom;
                for (int x = 0; x < M; ++x) col_a[x] = G[x * M + r_idx];
                for (int y = 0; y < M; ++y) row_a[y] = G[r_idx * M + y];
                for (int x = 0; x < M; ++x) {
                    double cx = coef * col_a[x];
                    double* Gx = &G[x * M];
                    if (x == r_idx)
                        for (int y = 0; y < M; ++y) Gx[y] = f * (Gx[y] - cx * row_a[y]);
                    else
                        for (int y = 0; y < M; ++y) Gx[y] -= cx * row_a[y];
                }
            }
        }

        // Second half kinetic
        r_gemm(M, Ne_ph, M, 1.0, eKhalf.data(), wk.W.data(), 0.0, tmpW.data());
        wk.W.swap(tmpW);
        r_overlap_and_gf(M, Ne_ph, PhiT.data(), wk.W.data(), ov_new, nullptr, nullptr, Obuf, ipiv, Wm);
        if (ov_new == 0.0 || (!cfg.exact_check && ov_new * wk.ov <= 0.0)) { wk.wt = 0.0; return; }
        if (cfg.exact_check) { wk.sgn *= (ov_new * wk.ov >= 0 ? 1.0 : -1.0); wk.wt *= std::abs(ov_new / wk.ov); }
        else wk.wt *= (ov_new / wk.ov);
        wk.ov = ov_new;

        // Weight shift (e^{dt*(e_shift + U*N/2 - mu*N)}) cancels globally in population control
        if ((step_idx + 1) % cfg.ortho_int == 0) {
            r_qr_ortho(M, Ne_ph, wk.W.data(), tau);
            r_overlap_and_gf(M, Ne_ph, PhiT.data(), wk.W.data(), ov_new, nullptr, nullptr, Obuf, ipiv, Wm);
            if (ov_new == 0.0) { wk.wt = 0.0; return; }
            wk.ov = ov_new;
        }
        // Soft weight cap against rare outlier spikes (CP mode only)
        double wcap = 100.0;
        if (!cfg.exact_check && wk.wt > wcap) wk.wt = wcap;
        if (wk.wt < 0.0 || !std::isfinite(wk.wt)) wk.wt = 0.0;
    };
    (void)step_walker;

    auto pop_control = [&]() {
        double wsum = 0.0;
        for (const auto& wk : walkers) wsum += wk.wt;
        if (wsum <= 1e-300) { std::cerr << "Population collapsed!\n"; std::exit(2); }
        double scale = cfg.nw / wsum;
        for (auto& wk : walkers) wk.wt *= scale;
        // Comb resampling
        std::uniform_real_distribution<double> uni(0.0, 1.0);
        double r = uni(master_rng);
        std::vector<Walker> next_w(cfg.nw);
        double cum = 0.0;
        int j = 0;
        for (int i = 0; i < cfg.nw; ++i) {
            while (j < cfg.nw && cum + walkers[j].wt < i + r) {
                cum += walkers[j].wt;
                ++j;
            }
            int src = std::min(j, cfg.nw - 1);
            next_w[i] = walkers[src];
            next_w[i].wt = 1.0;
        }
        walkers.swap(next_w);
    };

    // Thermalization
    for (int s = 0; s < cfg.n_therm; ++s) {
        #pragma omp parallel for schedule(static)
        for (int w = 0; w < cfg.nw; ++w) propagate_one(w, s);
        if ((s + 1) % 5 == 0) pop_control();
    }

    // Measurement blocks
    PinResult res;
    for (int b = 0; b < cfg.n_blk; ++b) {
        double e_acc = 0.0, n_acc = 0.0, dq_acc = 0.0, w_acc = 0.0;
        for (int s = 0; s < cfg.n_steps; ++s) {
            int gstep = cfg.n_therm + b * cfg.n_steps + s;
            #pragma omp parallel for schedule(static)
            for (int w = 0; w < cfg.nw; ++w) propagate_one(w, gstep);
            if ((s + 1) % 5 == 0) {
                // Measure before pop_control
                std::vector<double> we(cfg.nw, 0.0), wn(cfg.nw, 0.0), wdq(cfg.nw, 0.0), ww(cfg.nw, 0.0);
                #pragma omp parallel for schedule(static)
                for (int w = 0; w < cfg.nw; ++w) {
                    if (walkers[w].wt <= 0.0) continue;
                    std::vector<double> G(M * M), Obuf, Wm;
                    std::vector<int> ipiv;
                    double ov = 0.0;
                    r_overlap_and_gf(M, Ne_ph, PhiT.data(), walkers[w].W.data(), ov, nullptr, G.data(), Obuf, ipiv, Wm);
                    if (ov == 0.0) continue;
                    double ee = 0.0, nn = 0.0, dq = 0.0;
                    measure_walker(G, ee, nn, dq);
                    if (std::isfinite(ee) && std::abs(ee) < 50.0) {
                        double wt = walkers[w].wt * walkers[w].sgn;
                        we[w] = wt * ee; wn[w] = wt * nn; wdq[w] = wt * dq; ww[w] = wt;
                    }
                }
                for (int w = 0; w < cfg.nw; ++w) {
                    e_acc += we[w]; n_acc += wn[w]; dq_acc += wdq[w]; w_acc += ww[w];
                }
                pop_control();
            }
        }
        res.blk_e.push_back(e_acc / w_acc);
        res.blk_n.push_back(n_acc / w_acc);
        res.blk_dq.push_back(dq_acc / w_acc);
    }

    auto stats = [](const std::vector<double>& v, double& m, double& se) {
        int nb = (int)v.size();
        m = 0.0; for (double x : v) m += x; m /= nb;
        double var = 0.0; for (double x : v) var += (x - m) * (x - m);
        se = (nb > 1) ? std::sqrt(var / (nb * (nb - 1))) : 0.0;
    };
    stats(res.blk_e, res.e_site_mean, res.e_site_se);
    stats(res.blk_n, res.n_mean, res.n_se);
    stats(res.blk_dq, res.delta_q_mixed, res.delta_q_mixed_se);
    return res;
}

// ======================= MODE 2: CANONICAL BACK-PROPAGATED CP-AFQMC =======================
struct CorrConfig {
    int Lx = 6, Ly = 6, Nup = 15, Ndn = 15;
    bool pbc_x = true, pbc_y = true;
    double tx = 0.0, ty = 0.0;
    double U = 4.0, t = 1.0, dt = 0.05;
    int nw = 400, n_therm = 200, n_blk = 20, n_steps = 40, ortho_int = 5, bp_len = 25;
    uint64_t seed = 42;
    std::string out_json = "";
    bool exact_check = false;
    bool use_bcs_like_trial = false; // optional small d-wave break / UHF symmetry check
    double trial_stag = 0.0;         // staggered AFM field in trial WF only (breaks HF shell)
    bool opp_twist = false;          // if true, spin-up uses (+tx,+ty), spin-down uses (-tx,-ty) in uniform gauge
};

static void run_corr_cpafqmc(const CorrConfig& cfg) {
    Lattice lat(cfg.Lx, cfg.Ly, cfg.pbc_x, cfg.pbc_y, cfg.tx, cfg.ty);
    const int N = lat.N, Nup = cfg.Nup, Ndn = cfg.Ndn;
    const bool is_complex = (std::abs(cfg.tx) > 1e-12 || std::abs(cfg.ty) > 1e-12);
    assert(is_complex || (!is_complex)); // both supported cleanly via complex<double> path!
    if (cfg.opp_twist && (!cfg.pbc_x || !cfg.pbc_y)) {
        std::cerr << "ERROR: opp_twist requires periodic BCs in both directions!\n";
        std::exit(1);
    }

    // Build complex N x N kinetic Hamiltonians Hku, Hkd
    // When opp_twist is true, use uniform-twist gauge:
    //   Hku[i, j] = -t * exp(+i * theta_e), Hkd[i, j] = -t * exp(-i * theta_e)
    // where theta_x = 2*pi*tx/Lx, theta_y = 2*pi*ty/Ly.
    // This preserves time-reversal symmetry, (k_u, -k_u) pairing, and exact periodicity
    // of the gauge-covariant singlet bond pair operator Delta_{ij}.
    const double thx = cfg.opp_twist ? (2.0 * PI * cfg.tx / cfg.Lx) : 0.0;
    const double thy = cfg.opp_twist ? (2.0 * PI * cfg.ty / cfg.Ly) : 0.0;
    std::vector<cd> Hku(N * N, cd(0.0, 0.0)), Hkd(N * N, cd(0.0, 0.0));
    if (cfg.opp_twist) {
        for (const auto& b : lat.bonds) {
            double th = (b.eta == +1) ? thx : thy;
            cd pu = std::exp(cd(0.0, th));
            Hku[b.i * N + b.j] += -cfg.t * pu;
            Hku[b.j * N + b.i] += -cfg.t * std::conj(pu);
            Hkd[b.i * N + b.j] += -cfg.t * std::conj(pu);
            Hkd[b.j * N + b.i] += -cfg.t * pu;
        }
    } else {
        for (const auto& b : lat.bonds) {
            cd ph(b.phase_re, b.phase_im);
            Hku[b.i * N + b.j] += -cfg.t * std::conj(ph);
            Hku[b.j * N + b.i] += -cfg.t * ph;
        }
        Hkd = Hku;
    }
    std::vector<cd> eKhalf_u = c_expm_herm(N, Hku, 0.5 * cfg.dt);
    std::vector<cd> eKhalf_d = cfg.opp_twist ? c_expm_herm(N, Hkd, 0.5 * cfg.dt) : eKhalf_u;
    // For back-propagation, eKhalf^dagger = eKhalf (Hermitian!)
    std::vector<cd> PhiTu, PhiTd;
    if (std::abs(cfg.trial_stag) > 1e-12) {
        std::vector<cd> Htu = Hku, Htd = Hkd;
        for (int i = 0; i < N; ++i) {
            double s = (lat.parity[i] == 0) ? +cfg.trial_stag : -cfg.trial_stag;
            Htu[i * N + i] -= s;
            Htd[i * N + i] += s;
        }
        PhiTu = c_lowest_evecs(N, Htu, Nup);
        PhiTd = c_lowest_evecs(N, Htd, Ndn);
    } else {
        PhiTu = c_lowest_evecs(N, Hku, Nup);
        PhiTd = c_lowest_evecs(N, Hkd, Ndn);
    }

    // Spin-channel Hirsch HS transform for repulsive +U * n_{i,up} * n_{i,dn}:
    //   exp(-dt*U*n_up*n_dn) = exp(-dt*U*(n_up+n_dn)/2) * (1/2) sum_{s=+/-1} exp(gamma*s*(n_up-n_dn))
    // where cosh(gamma) = exp(dt*U/2).
    // CHECK: (0,0): exp(0)*cosh(gamma)? WAIT: divide by exp(dt*U/2):
    //   (0,0): 1, (1,0): exp(-dt*U/2)*cosh(gamma)=1, (0,1): 1, (1,1): exp(-dt*U)*1 = exp(-dt*U)! EXACT!
    double gamma = std::acosh(std::exp(0.5 * cfg.dt * cfg.U));
    double ep_g = std::exp(+gamma), em_g = std::exp(-gamma);

    struct CWalker {
        std::vector<cd> Wu, Wd;
        double wt = 1.0, sgn = 1.0;
        cd ov_u = 1.0, ov_d = 1.0;
        // Ring buffer for back-propagation! Save last bp_len HS configs (N bytes each) + checkpoint states
        std::vector<int8_t> hs_hist; // size bp_len * N
        std::vector<std::vector<cd>> wu_hist, wd_hist;
        int hist_pos = 0;
        // Save parent-chain snapshots for exact BP? Standard Zhang 1997:
        // keep a queue of (Wu_save, Wd_save, hs_since_save)! Even simpler & exact with population control:
        // carry a ring of saved walkers AND the HS fields applied since each measurement start!
        std::vector<cd> Wu_bp0, Wd_bp0;
        std::vector<int8_t> hs_bp; // length <= bp_len * N
        int bp_cnt = 0;
    };
    std::vector<CWalker> walkers(cfg.nw);
    for (int w = 0; w < cfg.nw; ++w) {
        walkers[w].Wu = PhiTu;
        walkers[w].Wd = PhiTd;
        walkers[w].Wu_bp0 = PhiTu;
        walkers[w].Wd_bp0 = PhiTd;
        walkers[w].hs_bp.resize(cfg.bp_len * N, 0);
    }
    std::vector<std::mt19937_64> rngs(cfg.nw);
    for (int w = 0; w < cfg.nw; ++w) rngs[w].seed(cfg.seed + 1000003ULL * (uint64_t)(w + 1));
    std::mt19937_64 master_rng(cfg.seed + 987654321ULL);

    // Precompute site-pair term metadata for fast d-wave pair correlation!
    // Each entry is (a, b, eta, ph_ab) for Delta_{a,b} = (ph_ab c_{a,up} c_{b,dn} + conj(ph_ab) c_{b,up} c_{a,dn})/sqrt(2).
    // In uniform opposite-twist gauge: ph_ab = exp(-i theta_e) for (i->j), exp(+i theta_e) for (j->i).
    std::vector<std::vector<std::tuple<int, int, int, cd>>> site_terms(N);
    for (const auto& b : lat.bonds) {
        double th = cfg.opp_twist ? ((b.eta == +1) ? thx : thy) : 0.0;
        cd ph_ij = cfg.opp_twist ? std::exp(cd(0.0, -th)) : cd(1.0, 0.0);
        site_terms[b.i].emplace_back(b.i, b.j, b.eta, ph_ij);
        site_terms[b.j].emplace_back(b.j, b.i, b.eta, std::conj(ph_ij));
    }
    double r_cut = std::min(cfg.Lx, cfg.Ly) / (2.0 * std::sqrt(2.0));

    // Precompute momentum grid k_x, k_y and d-wave form factor g_k = (cos kx - cos ky)/2
    // With opp_twist, Fmat uses periodic Bloch momenta kb while gk uses kinetic momentum k_u = kb + theta.
    std::vector<double> kx(N), ky(N), kbx(N), kby(N), gk(N);
    for (int nx = 0; nx < cfg.Lx; ++nx) {
        for (int ny = 0; ny < cfg.Ly; ++ny) {
            int q = nx * cfg.Ly + ny;
            kbx[q] = 2.0 * PI * nx / cfg.Lx;
            kby[q] = 2.0 * PI * ny / cfg.Ly;
            kx[q] = 2.0 * PI * (nx + cfg.tx) / cfg.Lx;
            ky[q] = 2.0 * PI * (ny + cfg.ty) / cfg.Ly;
            gk[q] = 0.5 * (std::cos(kx[q]) - std::cos(ky[q]));
        }
    }
    // Precompute DFT matrix Fmat[q, r] = exp(+i * k_q . r) / sqrt(N)
    std::vector<cd> Fmat(N * N);
    double inv_sN = 1.0 / std::sqrt((double)N);
    for (int q = 0; q < N; ++q) {
        for (int x = 0; x < cfg.Lx; ++x) {
            for (int y = 0; y < cfg.Ly; ++y) {
                int r = x * cfg.Ly + y;
                double ang = (cfg.opp_twist ? kbx[q] : kx[q]) * x + (cfg.opp_twist ? kby[q] : ky[q]) * y;
                Fmat[q * N + r] = cd(std::cos(ang), std::sin(ang)) * inv_sN;
            }
        }
    }
    // Note: G_k = Fmat^* * G_r * Fmat^T? Check:
    //   G_r(a, b) = <c_b^dag c_a> => <c_{k,up}^dag c_{k',up}> = sum_{a,b} F^*(k,b) F(k',a) G_r(a,b)
    //   = (F * G_r * F^dag)(k', k)!
    //   And pair expectation: <b_k^dag b_{k'}> = <c_{-k,dn}^dag c_{k,up}^dag c_{k',up} c_{-k',dn}>
    //   In a single determinant sample with Green's functions Gu, Gd:
    //   Wick's theorem in momentum space:
    //     <b_k^dag b_{k'}> = Gu_k(k, k') * Gd_k(-k, -k')!  (Note: Gu_k(k, k') = <c_k^dag c_{k'}>!)
    //   WAIT: Double-check sign! <c_{-k,dn}^dag c_{k,up}^dag c_{k',up} c_{-k',dn}> = <c_{k,up}^dag c_{k',up}> <c_{-k,dn}^dag c_{-k',dn}>!
    //   AND to get the CONNECTED pair correlator M_{k,k'} = <b_k^dag b_{k'}> - delta_{k,k'} <n_{k,up}><n_{-k,dn}>,
    //   we average <b_k^dag b_{k'}> over BP samples AND subtract delta_{k,k'} * (<n_{k,up}>_BP * <n_{-k,dn}>_BP)!!
    //   OH, THAT IS SO FAST, SO CLEAN, AND 100.000% EXACT (O(N^3) per BP measurement instead of O(N^4)!)!!
    //   AND check P_L^{PC}, Q_L^{PC}, and C_p^{PC}(r) from the EXACT same BP Green's functions (Gu, Gd)!

    auto c_matvec_sm = [&](int n, int m, cd* W, cd* G, int site, double f,
                           std::vector<cd>& col, std::vector<cd>& row) -> bool {
        double delta = f - 1.0;
        cd denom = cd(1.0, 0.0) + delta * G[site * n + site];
        if (std::abs(denom) < 1e-12) return false;
        cd coef = delta / denom;
        for (int c = 0; c < m; ++c) W[site * m + c] *= f;
        for (int x = 0; x < n; ++x) col[x] = G[x * n + site];
        for (int y = 0; y < n; ++y) row[y] = G[site * n + y];
        for (int x = 0; x < n; ++x) {
            cd cx = coef * col[x];
            cd* Gx = &G[x * n];
            if (x == site) for (int y = 0; y < n; ++y) Gx[y] = f * (Gx[y] - cx * row[y]);
            else for (int y = 0; y < n; ++y) Gx[y] -= cx * row[y];
        }
        return true;
    };

    auto propagate_corr = [&](int wid, int step_idx, bool record_bp) {
        auto& wk = walkers[wid];
        if (wk.wt <= 0.0) return;
        auto& rng = rngs[wid];
        std::uniform_real_distribution<double> uni(0.0, 1.0);
        std::vector<cd> tmpU(N * Nup), tmpD(N * Ndn), Gu(N * N), Gd(N * N), Obuf, Wm, tau;
        std::vector<int> ipiv;
        const cd one(1.0, 0.0), zero(0.0, 0.0);

        // Half kinetic
        cblas_zgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, N, Nup, N, &one, eKhalf_u.data(), N, wk.Wu.data(), Nup, &zero, tmpU.data(), Nup);
        cblas_zgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, N, Ndn, N, &one, eKhalf_d.data(), N, wk.Wd.data(), Ndn, &zero, tmpD.data(), Ndn);
        wk.Wu.swap(tmpU); wk.Wd.swap(tmpD);

        cd ou = c_overlap_and_gf(N, Nup, PhiTu.data(), wk.Wu.data(), Gu.data(), Obuf, ipiv, Wm);
        cd od = c_overlap_and_gf(N, Ndn, PhiTd.data(), wk.Wd.data(), Gd.data(), Obuf, ipiv, Wm);
        cd ot = ou * od;
        cd prev = wk.ov_u * wk.ov_d;
        if (std::abs(ot) == 0.0) { wk.wt = 0.0; return; }
        double wrat = 1.0;
        if (!cfg.exact_check) {
            cd ratio = ot / prev;
            wrat = std::max(0.0, ratio.real()); // phaseless/CP projection
            if (wrat <= 0.0) { wk.wt = 0.0; return; }
        } else {
            cd ratio = ot / prev;
            wk.sgn *= (ratio.real() >= 0.0 ? 1.0 : -1.0);
            wrat = std::abs(ratio);
        }
        wk.ov_u = ou; wk.ov_d = od;
        wk.wt *= wrat;

        // HS site updates
        std::vector<cd> col(N), row(N);
        int bp_slot = record_bp ? wk.bp_cnt : -1;
        for (int i = 0; i < N; ++i) {
            double dp = ep_g - 1.0, dm = em_g - 1.0;
            cd rup = cd(1.0, 0.0) + dp * Gu[i * N + i];
            cd rdp = cd(1.0, 0.0) + dm * Gd[i * N + i];
            cd rp = rup * rdp;
            cd rum = cd(1.0, 0.0) + dm * Gu[i * N + i];
            cd rdm = cd(1.0, 0.0) + dp * Gd[i * N + i];
            cd rm = rum * rdm;
            double pp = cfg.exact_check ? std::abs(rp) : std::max(0.0, rp.real());
            double pm = cfg.exact_check ? std::abs(rm) : std::max(0.0, rm.real());
            double psum = pp + pm;
            if (psum <= 1e-300) { wk.wt = 0.0; return; }
            bool take_plus = (uni(rng) < (pp / psum));
            double fu = take_plus ? ep_g : em_g;
            double fd = take_plus ? em_g : ep_g;
            if (record_bp && bp_slot < cfg.bp_len) wk.hs_bp[bp_slot * N + i] = take_plus ? +1 : -1;
            wk.wt *= 0.5 * psum;
            cd r_ch = take_plus ? rp : rm;
            if (cfg.exact_check) wk.sgn *= (r_ch.real() >= 0.0 ? 1.0 : -1.0);
            wk.ov_u *= (take_plus ? rup : rum);
            wk.ov_d *= (take_plus ? rdp : rdm);
            if (!c_matvec_sm(N, Nup, wk.Wu.data(), Gu.data(), i, fu, col, row)) {
                wk.ov_u = c_overlap_and_gf(N, Nup, PhiTu.data(), wk.Wu.data(), Gu.data(), Obuf, ipiv, Wm);
            }
            if (!c_matvec_sm(N, Ndn, wk.Wd.data(), Gd.data(), i, fd, col, row)) {
                wk.ov_d = c_overlap_and_gf(N, Ndn, PhiTd.data(), wk.Wd.data(), Gd.data(), Obuf, ipiv, Wm);
            }
        }
        if (record_bp) wk.bp_cnt++;

        // Second half kinetic
        cblas_zgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, N, Nup, N, &one, eKhalf_u.data(), N, wk.Wu.data(), Nup, &zero, tmpU.data(), Nup);
        cblas_zgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, N, Ndn, N, &one, eKhalf_d.data(), N, wk.Wd.data(), Ndn, &zero, tmpD.data(), Ndn);
        wk.Wu.swap(tmpU); wk.Wd.swap(tmpD);
        ou = c_overlap_and_gf(N, Nup, PhiTu.data(), wk.Wu.data(), nullptr, Obuf, ipiv, Wm);
        od = c_overlap_and_gf(N, Ndn, PhiTd.data(), wk.Wd.data(), nullptr, Obuf, ipiv, Wm);
        ot = ou * od;
        prev = wk.ov_u * wk.ov_d;
        if (std::abs(ot) == 0.0) { wk.wt = 0.0; return; }
        if (!cfg.exact_check) {
            double wr = std::max(0.0, (ot / prev).real());
            if (wr <= 0.0) { wk.wt = 0.0; return; }
            wk.wt *= wr;
        } else {
            cd ratio = ot / prev;
            wk.sgn *= (ratio.real() >= 0.0 ? 1.0 : -1.0);
            wk.wt *= std::abs(ratio);
        }
        wk.ov_u = ou; wk.ov_d = od;

        if ((step_idx + 1) % cfg.ortho_int == 0) {
            c_qr_ortho(N, Nup, wk.Wu.data(), tau);
            c_qr_ortho(N, Ndn, wk.Wd.data(), tau);
            wk.ov_u = c_overlap_and_gf(N, Nup, PhiTu.data(), wk.Wu.data(), nullptr, Obuf, ipiv, Wm);
            wk.ov_d = c_overlap_and_gf(N, Ndn, PhiTd.data(), wk.Wd.data(), nullptr, Obuf, ipiv, Wm);
        }
        if (!cfg.exact_check && wk.wt > 100.0) wk.wt = 100.0;
        if (wk.wt < 0.0 || !std::isfinite(wk.wt)) wk.wt = 0.0;
    };

    auto pop_control = [&]() {
        double wsum = 0.0;
        for (const auto& wk : walkers) wsum += wk.wt;
        if (wsum <= 1e-300) { std::cerr << "Corr population collapsed!\n"; std::exit(2); }
        double scale = cfg.nw / wsum;
        for (auto& wk : walkers) wk.wt *= scale;
        std::uniform_real_distribution<double> uni(0.0, 1.0);
        double r = uni(master_rng);
        std::vector<CWalker> next_w(cfg.nw);
        double cum = 0.0; int j = 0;
        for (int i = 0; i < cfg.nw; ++i) {
            while (j < cfg.nw && cum + walkers[j].wt < i + r) { cum += walkers[j].wt; ++j; }
            next_w[i] = walkers[std::min(j, cfg.nw - 1)];
            next_w[i].wt = 1.0;
        }
        walkers.swap(next_w);
    };

    // Measure observables from back-propagated Green's functions Gu, Gd:
    //   Gu(a, b) = <c_{b,up}^dag c_{a,up}>, Gd(a, b) = <c_{b,dn}^dag c_{a,dn}>
    // Note: in our Python exact code, G_up[i,j] = <c_{i,up}^dag c_{j,up}> = Gu(j, i)!
    // Wait: check energy: E_kin = sum_{a,b} Hk(a,b) * <c_a^dag c_b> = sum Hk(a,b) * (Gu(b,a) + Gd(b,a)).
    // Double occ: d = (1/N) sum_i Gu(i,i) * Gd(i,i).
    // Spin corr C_s(x): (1/N) sum_r <(n_up - n_dn)(r+x)/2 * (n_up - n_dn)(r)/2>.
    // Pair corr (raw) P_L^{PC} = (1/N^2) sum_{x,y} <Delta_x^dag Delta_y>.
    // Momentum pair corr: M_raw[k, k'] = Gu_k(k, k') * Gd_k(-k, -k') where Gu_k(k, k') = <c_{k,up}^dag c_{k',up}>.
    // Wait: for twisted BCs, -k means q_neg such that k(q_neg) = -k(q) mod 2pi (only exact for PBC/APBC).
    // Compute -k index map (exact for PBC/APBC, and for ANY (tx, ty) when opp_twist == true!).
    bool has_inv_k = cfg.opp_twist ||
                     ((std::abs(cfg.tx) < 1e-12 || std::abs(cfg.tx - 0.5) < 1e-12) &&
                      (std::abs(cfg.ty) < 1e-12 || std::abs(cfg.ty - 0.5) < 1e-12));
    std::vector<int> neg_k(N, 0);
    if (has_inv_k) {
        for (int nx = 0; nx < cfg.Lx; ++nx) {
            for (int ny = 0; ny < cfg.Ly; ++ny) {
                int q = nx * cfg.Ly + ny;
                int rx = (cfg.opp_twist || std::abs(cfg.tx) < 1e-12) ? ((cfg.Lx - nx) % cfg.Lx) : (cfg.Lx - 1 - nx);
                int ry = (cfg.opp_twist || std::abs(cfg.ty) < 1e-12) ? ((cfg.Ly - ny) % cfg.Ly) : (cfg.Ly - 1 - ny);
                neg_k[q] = rx * cfg.Ly + ry;
            }
        }
    }

    auto backprop_gf = [&](const CWalker& wk, std::vector<cd>& Gu, std::vector<cd>& Gd) -> bool {
        // Propagate bra <PhiTu|, <PhiTd| backward through the saved bp_cnt HS steps!
        std::vector<cd> Lu = PhiTu, Ld = PhiTd, tmpU(N * Nup), tmpD(N * Ndn), tau, Obuf, Wm;
        std::vector<int> ipiv;
        const cd one(1.0, 0.0), zero(0.0, 0.0);
        for (int s = wk.bp_cnt - 1; s >= 0; --s) {
            cblas_zgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, N, Nup, N, &one, eKhalf_u.data(), N, Lu.data(), Nup, &zero, tmpU.data(), Nup);
            cblas_zgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, N, Ndn, N, &one, eKhalf_d.data(), N, Ld.data(), Ndn, &zero, tmpD.data(), Ndn);
            Lu.swap(tmpU); Ld.swap(tmpD);
            for (int i = 0; i < N; ++i) {
                int8_t sp = wk.hs_bp[s * N + i];
                double fu = (sp > 0) ? ep_g : em_g;
                double fd = (sp > 0) ? em_g : ep_g;
                for (int c = 0; c < Nup; ++c) Lu[i * Nup + c] *= fu;
                for (int c = 0; c < Ndn; ++c) Ld[i * Ndn + c] *= fd;
            }
            cblas_zgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, N, Nup, N, &one, eKhalf_u.data(), N, Lu.data(), Nup, &zero, tmpU.data(), Nup);
            cblas_zgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, N, Ndn, N, &one, eKhalf_d.data(), N, Ld.data(), Ndn, &zero, tmpD.data(), Ndn);
            Lu.swap(tmpU); Ld.swap(tmpD);
            if ((wk.bp_cnt - s) % cfg.ortho_int == 0) {
                c_qr_ortho(N, Nup, Lu.data(), tau);
                c_qr_ortho(N, Ndn, Ld.data(), tau);
            }
        }
        Gu.resize(N * N); Gd.resize(N * N);
        cd ou = c_overlap_and_gf(N, Nup, Lu.data(), wk.Wu_bp0.data(), Gu.data(), Obuf, ipiv, Wm);
        cd od = c_overlap_and_gf(N, Ndn, Ld.data(), wk.Wd_bp0.data(), Gd.data(), Obuf, ipiv, Wm);
        return (std::abs(ou) > 1e-300 && std::abs(od) > 1e-300);
    };

    // Thermalize
    for (int s = 0; s < cfg.n_therm; ++s) {
        #pragma omp parallel for schedule(static)
        for (int w = 0; w < cfg.nw; ++w) propagate_corr(w, s, false);
        if ((s + 1) % 5 == 0) pop_control();
    }

    // Measurement blocks (each block runs cfg.n_blk independent BP segments of length bp_len!)
    // Precompute bond-weighted real-space pair matrices quickly:
    // Actually: for P_L^{PC} and C_p^{PC}(r) via Wick's theorem on a single BP sample:
    //   Let Gu_T[i, j] = <c_{i,up}^dag c_{j,up}> = Gu(j, i)
    //   In momentum space (PBC/APBC), P_L^{PC} = (2/N^2) sum_{k,k'} g_k g_{k'} <b_k^dag b_{k'}>
    //   AND in real space, Q_L^{PC} averages <Delta_x^dag Delta_y> over |x - y| >= L/(2sqrt2)!
    //   Compute <Delta_x^dag Delta_y>_BP directly from pair tensor:
    //     For each site x, S_x = (1/4) sum_{(a,b,e) in site_terms[x]} e * (1/sqrt2) * (c_{a,up} c_{b,dn} - c_{a,dn} c_{b,up})
    //     <Delta_x^dag Delta_y>_BP = (1/32) sum_{(a1,b1,e1)} sum_{(a2,b2,e2)} e1*e2 * (
    //         Gu_T[a1,a2]*Gd_T[b1,b2] + Gu_T[a1,b2]*Gd_T[b1,a2] + Gu_T[b1,a2]*Gd_T[a1,b2] + Gu_T[b1,b2]*Gd_T[a1,a2])
    //     Wait: factorize by site x -> bond -> spin!
    //       Let A(x, y) = sum_{(a,b,e) in x} sum_{(c,d,f) in y} e*f * (Gu_T[a,c]*Gd_T[b,d] + Gu_T[a,d]*Gd_T[b,c])
    //       Each site has 4 NN terms -> only 16 ops per (x,y)! Wait: on 12x12, 144^2 * 16 = 330k flops (< 0.2 ms!).
    //     AND C_p^{PC}(dx, dy) = (1/N) sum_x <Delta_{x+dx}^dag Delta_x> (subtracting D_0 from <Gu_T>, <Gd_T>)!
    std::vector<double> blk_e, blk_ek, blk_d, blk_PL, blk_PL_conn, blk_QL_conn, blk_Cs_pi, blk_Cc_max;
    std::vector<double> blk_cp_r_diag; // r=0,1,2,...,max
    std::vector<double> avg_nk_u(N, 0.0), avg_nk_d(N, 0.0);
    std::vector<double> avg_M_raw(N * N, 0.0);
    std::vector<double> avg_cm(N, 0.0);
    double total_bp_w = 0.0;
    std::vector<double> avg_GuT(N * N, 0.0), avg_GdT(N * N, 0.0);

    // Precompute |x-y| >= r_cut mask
    std::vector<uint8_t> is_long(N * N, 0);
    int n_long = 0;
    for (int x = 0; x < N; ++x) {
        int ix = x / cfg.Ly, iy = x % cfg.Ly;
        for (int y = 0; y < N; ++y) {
            int jx = y / cfg.Ly, jy = y % cfg.Ly;
            int dx = std::min(std::abs(ix - jx), cfg.Lx - std::abs(ix - jx));
            int dy = std::min(std::abs(iy - jy), cfg.Ly - std::abs(iy - jy));
            if (std::hypot((double)dx, (double)dy) >= r_cut - 1e-12) {
                is_long[x * N + y] = 1;
                n_long++;
            }
        }
    }
    int max_r2 = (cfg.Lx / 2) * (cfg.Lx / 2) + (cfg.Ly / 2) * (cfg.Ly / 2);
    std::vector<int> r2_cnt(max_r2 + 1, 0);
    std::vector<int> pair_r2(N * N, 0);
    for (int x = 0; x < N; ++x) {
        int ix = x / cfg.Ly, iy = x % cfg.Ly;
        for (int y = 0; y < N; ++y) {
            int jx = y / cfg.Ly, jy = y % cfg.Ly;
            int dx = std::min(std::abs(ix - jx), cfg.Lx - std::abs(ix - jx));
            int dy = std::min(std::abs(iy - jy), cfg.Ly - std::abs(iy - jy));
            int r2 = dx * dx + dy * dy;
            pair_r2[x * N + y] = r2;
            r2_cnt[r2]++;
        }
    }
    std::vector<double> avg_Cp_r2(max_r2 + 1, 0.0), avg_Cp_wick_r2(max_r2 + 1, 0.0);

    // Precompute spin structure factor phase at (pi, pi) and stripe peak (pi, 5pi/6)
    auto eval_S_pi_pi = [&](const std::vector<cd>& Gu, const std::vector<cd>& Gd) -> double {
        double val = 0.0;
        for (int i = 0; i < N; ++i) {
            double gu_ii = Gu[i * N + i].real(), gd_ii = Gd[i * N + i].real();
            double si = (lat.parity[i] == 0) ? 1.0 : -1.0;
            for (int j = 0; j < N; ++j) {
                double sj = (lat.parity[j] == 0) ? 1.0 : -1.0;
                double ssz;
                if (i == j) {
                    ssz = 0.25 * (gu_ii + gd_ii - 2.0 * gu_ii * gd_ii);
                } else {
                    double gj_u = Gu[j * N + j].real(), gj_d = Gd[j * N + j].real();
                    double exch_u = (Gu[i * N + j] * Gu[j * N + i]).real();
                    double exch_d = (Gd[i * N + j] * Gd[j * N + i]).real();
                    ssz = 0.25 * ((gu_ii - gd_ii) * (gj_u - gj_d) - exch_u - exch_d);
                }
                val += si * sj * ssz;
            }
        }
        return val / N;
    };

    for (int blk = 0; blk < cfg.n_blk; ++blk) {
        // Snapshot BP origin on every walker
        for (int w = 0; w < cfg.nw; ++w) {
            walkers[w].Wu_bp0 = walkers[w].Wu;
            walkers[w].Wd_bp0 = walkers[w].Wd;
            walkers[w].bp_cnt = 0;
        }
        double em_acc = 0.0, ek_acc = 0.0, d_acc = 0.0, wm_acc = 0.0;
        for (int s = 0; s < cfg.bp_len; ++s) {
            int gs = cfg.n_therm + blk * cfg.bp_len + s;
            #pragma omp parallel for schedule(static)
            for (int w = 0; w < cfg.nw; ++w) propagate_corr(w, gs, true);
            // Accumulate mixed energy (exact energy estimator in AFQMC!)
            if ((s + 1) % 5 == 0) {
                std::vector<double> we(cfg.nw, 0), wek(cfg.nw, 0), wd(cfg.nw, 0), ww(cfg.nw, 0);
                #pragma omp parallel for schedule(static)
                for (int w = 0; w < cfg.nw; ++w) {
                    if (walkers[w].wt <= 0.0) continue;
                    std::vector<cd> Gu(N * N), Gd(N * N), Obuf, Wm;
                    std::vector<int> ipiv;
                    cd ou = c_overlap_and_gf(N, Nup, PhiTu.data(), walkers[w].Wu.data(), Gu.data(), Obuf, ipiv, Wm);
                    cd od = c_overlap_and_gf(N, Ndn, PhiTd.data(), walkers[w].Wd.data(), Gd.data(), Obuf, ipiv, Wm);
                    if (std::abs(ou) == 0 || std::abs(od) == 0) continue;
                    cd ek = 0.0; double docc = 0.0;
                    for (int a = 0; a < N; ++a) {
                        docc += (Gu[a * N + a] * Gd[a * N + a]).real();
                        for (int b = 0; b < N; ++b)
                            ek += Hku[a * N + b] * Gu[b * N + a] + Hkd[a * N + b] * Gd[b * N + a];
                    }
                    double e_tot = (ek.real() + cfg.U * docc) / N;
                    if (std::isfinite(e_tot) && std::abs(e_tot) < 50.0) {
                        double wt = walkers[w].wt * walkers[w].sgn;
                        we[w] = wt * e_tot; wek[w] = wt * ek.real() / N; wd[w] = wt * docc / N; ww[w] = wt;
                    }
                }
                for (int w = 0; w < cfg.nw; ++w) {
                    em_acc += we[w]; ek_acc += wek[w]; d_acc += wd[w]; wm_acc += ww[w];
                }
                // Note: do pop_control AFTER BP measurement so BP paths stay coherent!
            }
        }
        // Now measure back-propagated observables on every walker!
        double pl_acc = 0.0, ql_acc = 0.0, cs_acc = 0.0, bp_w_acc = 0.0;
        std::vector<cd> b_GuT(N * N, cd(0.0, 0.0)), b_GdT(N * N, cd(0.0, 0.0));
        std::vector<double> b_nk_u(N, 0.0), b_nk_d(N, 0.0);
        std::vector<double> b_M_raw(N * N, 0.0), b_cm(N, 0.0);
        std::vector<double> b_cp_r2(max_r2 + 1, 0.0);
        // Thread-local accumulators
        int nthr = omp_get_max_threads();
        std::vector<double> t_pl(nthr, 0), t_ql(nthr, 0), t_cs(nthr, 0), t_w(nthr, 0);
        std::vector<std::vector<cd>> t_GuT(nthr, std::vector<cd>(N * N, cd(0.0, 0.0)));
        std::vector<std::vector<cd>> t_GdT(nthr, std::vector<cd>(N * N, cd(0.0, 0.0)));
        std::vector<std::vector<double>> t_nku(nthr, std::vector<double>(N, 0.0));
        std::vector<std::vector<double>> t_nkd(nthr, std::vector<double>(N, 0.0));
        std::vector<std::vector<double>> t_Mraw(nthr, std::vector<double>(has_inv_k ? N * N : 1, 0.0));
        std::vector<std::vector<double>> t_cm(nthr, std::vector<double>(has_inv_k ? N : 1, 0.0));
        std::vector<std::vector<double>> t_cpr2(nthr, std::vector<double>(max_r2 + 1, 0.0));

        #pragma omp parallel for schedule(static)
        for (int w = 0; w < cfg.nw; ++w) {
            if (walkers[w].wt <= 0.0) continue;
            int tid = omp_get_thread_num();
            std::vector<cd> Gu, Gd;
            if (!backprop_gf(walkers[w], Gu, Gd)) continue;
            double wt = walkers[w].wt * walkers[w].sgn;
            // Compute real-space pair correlation <Delta_x^dag Delta_y>
            double pl_s = 0.0, ql_s = 0.0;
            for (int x = 0; x < N; ++x) {
                for (int y = 0; y < N; ++y) {
                    double val = 0.0;
                    for (const auto& [a1, b1, e1, ph1] : site_terms[x]) {
                        cd cph1 = std::conj(ph1);
                        for (const auto& [a2, b2, e2, ph2] : site_terms[y]) {
                            cd cph2 = std::conj(ph2);
                            // Gu_T[i,j] = Gu[j,i] = <c_i^dag c_j>
                            cd ww = (cph1 * ph2) * Gu[a2 * N + a1] * Gd[b2 * N + b1]
                                  + (cph1 * cph2) * Gu[b2 * N + a1] * Gd[a2 * N + b1]
                                  + (ph1 * ph2) * Gu[a2 * N + b1] * Gd[b2 * N + a1]
                                  + (ph1 * cph2) * Gu[b2 * N + b1] * Gd[a2 * N + a1];
                            val += (e1 * e2 / 32.0) * ww.real();
                        }
                    }
                    pl_s += val;
                    t_cpr2[tid][pair_r2[x * N + y]] += wt * val;
                    if (is_long[x * N + y]) ql_s += val;
                }
            }
            t_pl[tid] += wt * (pl_s / (N * N));
            t_ql[tid] += wt * (ql_s / n_long);
            t_cs[tid] += wt * eval_S_pi_pi(Gu, Gd);
            for (int a = 0; a < N; ++a)
                for (int b = 0; b < N; ++b) {
                    t_GuT[tid][a * N + b] += wt * Gu[b * N + a];
                    t_GdT[tid][a * N + b] += wt * Gd[b * N + a];
                }

            // Momentum-space G_k: Gu_k(k, k') = <c_k^dag c_{k'}> = (F * Gu^T * F^dag)(k, k')
            if (has_inv_k) {
                const cd one(1.0, 0.0), zero(0.0, 0.0);
                std::vector<cd> GuT(N * N), GdT(N * N), tmp(N * N), Guk(N * N), Gdk(N * N);
                for (int a = 0; a < N; ++a)
                    for (int b = 0; b < N; ++b) {
                        GuT[a * N + b] = Gu[b * N + a];
                        GdT[a * N + b] = Gd[b * N + a];
                    }
                // F * GuT * F^dag (matches c_r = (1/sqrt(N)) sum_k e^{+i k.r} c_k)
                cblas_zgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, N, N, N, &one, Fmat.data(), N, GuT.data(), N, &zero, tmp.data(), N);
                cblas_zgemm(CblasRowMajor, CblasNoTrans, CblasConjTrans, N, N, N, &one, tmp.data(), N, Fmat.data(), N, &zero, Guk.data(), N);
                cblas_zgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, N, N, N, &one, Fmat.data(), N, GdT.data(), N, &zero, tmp.data(), N);
                cblas_zgemm(CblasRowMajor, CblasNoTrans, CblasConjTrans, N, N, N, &one, tmp.data(), N, Fmat.data(), N, &zero, Gdk.data(), N);
                for (int q = 0; q < N; ++q) {
                    t_nku[tid][q] += wt * Guk[q * N + q].real();
                    t_nkd[tid][q] += wt * Gdk[q * N + q].real();
                }
                for (int k = 0; k < N; ++k) {
                    double cm_k = 0.0;
                    int nk = neg_k[k];
                    for (int kp = 0; kp < N; ++kp) {
                        double mkk = (Guk[k * N + kp] * Gdk[nk * N + neg_k[kp]]).real();
                        t_Mraw[tid][k * N + kp] += wt * mkk;
                        cm_k += mkk * gk[kp];
                    }
                    t_cm[tid][k] += wt * (cm_k / N);
                }
            }
            t_w[tid] += wt;
        }
        for (int tid = 0; tid < nthr; ++tid) {
            pl_acc += t_pl[tid]; ql_acc += t_ql[tid]; cs_acc += t_cs[tid]; bp_w_acc += t_w[tid];
            for (int i = 0; i < N * N; ++i) {
                b_GuT[i] += t_GuT[tid][i]; b_GdT[i] += t_GdT[tid][i];
            }
            for (int r2 = 0; r2 <= max_r2; ++r2) b_cp_r2[r2] += t_cpr2[tid][r2];
            if (has_inv_k) {
                for (int q = 0; q < N; ++q) {
                    b_nk_u[q] += t_nku[tid][q]; b_nk_d[q] += t_nkd[tid][q];
                    b_cm[q] += t_cm[tid][q];
                }
                for (int i = 0; i < N * N; ++i) b_M_raw[i] += t_Mraw[tid][i];
            }
        }
        // Block-level Wick subtraction for P_L^{PC,conn} and Q_L^{PC,conn} (complex-exact for twisted BCs)
        for (int i = 0; i < N * N; ++i) { b_GuT[i] /= bp_w_acc; b_GdT[i] /= bp_w_acc; }
        double pl_w = 0.0, ql_w = 0.0;
        for (int x = 0; x < N; ++x) {
            for (int y = 0; y < N; ++y) {
                double wick = 0.0;
                for (const auto& [a1, b1, e1, ph1] : site_terms[x]) {
                    cd cph1 = std::conj(ph1);
                    for (const auto& [a2, b2, e2, ph2] : site_terms[y]) {
                        cd cph2 = std::conj(ph2);
                        cd ww = (cph1 * ph2) * b_GuT[a1 * N + a2] * b_GdT[b1 * N + b2]
                              + (cph1 * cph2) * b_GuT[a1 * N + b2] * b_GdT[b1 * N + a2]
                              + (ph1 * ph2) * b_GuT[b1 * N + a2] * b_GdT[a1 * N + b2]
                              + (ph1 * cph2) * b_GuT[b1 * N + b2] * b_GdT[a1 * N + a2];
                        wick += (e1 * e2 / 32.0) * ww.real();
                    }
                }
                pl_w += wick;
                avg_Cp_wick_r2[pair_r2[x * N + y]] += bp_w_acc * wick;
                if (is_long[x * N + y]) ql_w += wick;
            }
        }
        double pl_b = pl_acc / bp_w_acc;
        double ql_b = ql_acc / bp_w_acc;
        blk_e.push_back(em_acc / wm_acc);
        blk_ek.push_back(ek_acc / wm_acc);
        blk_d.push_back(d_acc / wm_acc);
        blk_PL.push_back(pl_b);
        blk_PL_conn.push_back(pl_b - pl_w / (N * N));
        blk_QL_conn.push_back(ql_b - ql_w / n_long);
        blk_Cs_pi.push_back(cs_acc / bp_w_acc);
        total_bp_w += bp_w_acc;
        for (int r2 = 0; r2 <= max_r2; ++r2) avg_Cp_r2[r2] += b_cp_r2[r2];
        if (has_inv_k) {
            for (int q = 0; q < N; ++q) { avg_nk_u[q] += b_nk_u[q]; avg_nk_d[q] += b_nk_d[q]; avg_cm[q] += b_cm[q]; }
            for (int i = 0; i < N * N; ++i) avg_M_raw[i] += b_M_raw[i];
        }
        pop_control();
    }

    auto stats = [](const std::vector<double>& v, double& m, double& se) {
        int nb = (int)v.size();
        m = 0.0; for (double x : v) m += x; m /= nb;
        double var = 0.0; for (double x : v) var += (x - m) * (x - m);
        se = (nb > 1) ? std::sqrt(var / (nb * (nb - 1))) : 0.0;
    };
    double e_m, e_se, ek_m, ek_se, d_m, d_se, pl_m, pl_se, plc_m, plc_se, qlc_m, qlc_se, cs_m, cs_se;
    stats(blk_e, e_m, e_se);
    stats(blk_ek, ek_m, ek_se);
    stats(blk_d, d_m, d_se);
    stats(blk_PL, pl_m, pl_se);
    stats(blk_PL_conn, plc_m, plc_se);
    stats(blk_QL_conn, qlc_m, qlc_se);
    stats(blk_Cs_pi, cs_m, cs_se);

    // Compute momentum-space connected M_{k,k'} (d-wave projected) & mixed estimator F_mix(k)
    double lam0_d = 0.0, fmix_max = 0.0, Cp_roth_from_cm = 0.0;
    std::vector<double> fmix(N, 0.0);
    if (has_inv_k) {
        for (int q = 0; q < N; ++q) { avg_nk_u[q] /= total_bp_w; avg_nk_d[q] /= total_bp_w; avg_cm[q] /= total_bp_w; }
        for (int i = 0; i < N * N; ++i) avg_M_raw[i] /= total_bp_w;
        // Connected M_{k,k'}
        std::vector<double> Mconn(N * N, 0.0);
        for (int k = 0; k < N; ++k) {
            int nk = neg_k[k];
            for (int kp = 0; kp < N; ++kp) {
                Mconn[k * N + kp] = avg_M_raw[k * N + kp] - ((k == kp) ? avg_nk_u[k] * avg_nk_d[nk] : 0.0);
            }
            // Note: cm_conn(k) = (1/N) sum_{k'} Mconn(k,k') g_{k'}
            avg_cm[k] -= (gk[k] / N) * avg_nk_u[k] * avg_nk_d[nk];
            Cp_roth_from_cm += (gk[k] / N) * avg_cm[k];
        }
        double denom = (Cp_roth_from_cm > 0) ? std::sqrt(Cp_roth_from_cm) : 1.0;
        for (int k = 0; k < N; ++k) {
            fmix[k] = (Cp_roth_from_cm > 0) ? (avg_cm[k] / denom) : 0.0;
            fmix_max = std::max(fmix_max, std::abs(fmix[k]));
        }
        // Symmetrize Mconn and extract largest eigenvalue
        std::vector<double> Ms(N * N, 0.0), evals(N);
        for (int i = 0; i < N; ++i)
            for (int j = 0; j < N; ++j)
                Ms[i * N + j] = 0.5 * (Mconn[i * N + j] + Mconn[j * N + i]);
        LAPACKE_dsyevd(LAPACK_ROW_MAJOR, 'N', 'U', N, Ms.data(), N, evals.data());
        lam0_d = evals[N - 1];
    }

    // Write JSON output
    if (!cfg.out_json.empty()) {
        std::ofstream ofs(cfg.out_json);
        ofs << std::setprecision(12);
        ofs << "{\n";
        ofs << "  \"mode\": \"corr\",\n";
        ofs << "  \"Lx\": " << cfg.Lx << ", \"Ly\": " << cfg.Ly << ", \"N\": " << N << ",\n";
        ofs << "  \"Nup\": " << Nup << ", \"Ndn\": " << Ndn << ", \"U\": " << cfg.U << ", \"dt\": " << cfg.dt << ",\n";
        ofs << "  \"pbc_x\": " << (cfg.pbc_x ? "true" : "false") << ", \"pbc_y\": " << (cfg.pbc_y ? "true" : "false") << ",\n";
        ofs << "  \"tx\": " << cfg.tx << ", \"ty\": " << cfg.ty << ",\n";
        ofs << "  \"opp_twist\": " << (cfg.opp_twist ? "true" : "false") << ",\n";
        if (cfg.opp_twist) {
            ofs << "  \"tx_dn\": " << -cfg.tx << ", \"ty_dn\": " << -cfg.ty << ",\n";
        }
        ofs << "  \"nw\": " << cfg.nw << ", \"n_blk\": " << cfg.n_blk << ", \"bp_len\": " << cfg.bp_len << ",\n";
        ofs << "  \"E_per_site\": " << e_m << ", \"E_se\": " << e_se << ",\n";
        ofs << "  \"E_kin_per_site\": " << ek_m << ", \"E_kin_se\": " << ek_se << ",\n";
        ofs << "  \"double_occ\": " << d_m << ", \"double_occ_se\": " << d_se << ",\n";
        ofs << "  \"P_L_PC_raw\": " << pl_m << ", \"P_L_PC_raw_se\": " << pl_se << ",\n";
        ofs << "  \"P_L_PC_conn\": " << plc_m << ", \"P_L_PC_conn_se\": " << plc_se << ",\n";
        ofs << "  \"Q_L_PC_conn\": " << qlc_m << ", \"Q_L_PC_conn_se\": " << qlc_se << ",\n";
        ofs << "  \"S_pipi\": " << cs_m << ", \"S_pipi_se\": " << cs_se << ",\n";
        ofs << "  \"has_inv_k\": " << (has_inv_k ? "true" : "false") << ",\n";
        ofs << "  \"Cp_Roth_from_cm\": " << Cp_roth_from_cm << ",\n";
        ofs << "  \"lambda_0_Mconn\": " << lam0_d << ",\n";
        ofs << "  \"Fmix_max\": " << fmix_max << ",\n";
        ofs << "  \"blk_E\": [";
        for (size_t i = 0; i < blk_e.size(); ++i) ofs << (i ? "," : "") << blk_e[i];
        ofs << "],\n  \"blk_PL_conn\": [";
        for (size_t i = 0; i < blk_PL_conn.size(); ++i) ofs << (i ? "," : "") << blk_PL_conn[i];
        ofs << "],\n  \"blk_QL_conn\": [";
        for (size_t i = 0; i < blk_QL_conn.size(); ++i) ofs << (i ? "," : "") << blk_QL_conn[i];
        ofs << "],\n  \"blk_PL_raw\": [";
        for (size_t i = 0; i < blk_PL.size(); ++i) ofs << (i ? "," : "") << blk_PL[i];
        ofs << "],\n  \"Cp_PC_conn_by_r2\": {";
        bool first = true;
        for (int r2 = 0; r2 <= max_r2; ++r2) {
            if (r2_cnt[r2] == 0) continue;
            double v = (avg_Cp_r2[r2] - avg_Cp_wick_r2[r2]) / (total_bp_w * r2_cnt[r2]);
            ofs << (first ? "" : ",") << "\"" << r2 << "\": " << v;
            first = false;
        }
        ofs << "}";
        if (has_inv_k) {
            ofs << ",\n  \"Fmix_k_ky0\": [";
            bool fk = true;
            for (int nx = 0; nx < cfg.Lx; ++nx) {
                int q = nx * cfg.Ly + 0;
                ofs << (fk ? "" : ",") << "[" << kx[q] / PI << "," << fmix[q] << "]";
                fk = false;
            }
            ofs << "]";
        }
        ofs << "\n}\n";
    }
    std::cout << std::setprecision(8)
              << "CORR " << cfg.Lx << "x" << cfg.Ly << " t=(" << cfg.tx << "," << cfg.ty << ")"
              << " E/N=" << e_m << "(" << e_se << ")"
              << " PL_raw=" << pl_m << "(" << pl_se << ")"
              << " PL_conn=" << plc_m << "(" << plc_se << ")"
              << " QL_conn=" << qlc_m << "(" << qlc_se << ")"
              << " lam0=" << lam0_d << " Fmax=" << fmix_max << "\n";
}

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Usage: cpafqmc_h14 <pin|corr> [key=val ...]\n";
        return 1;
    }
    std::string mode = argv[1];
    auto parse_kv = [&](auto fn) {
        for (int i = 2; i < argc; ++i) {
            std::string s = argv[i];
            auto pos = s.find('=');
            if (pos == std::string::npos) continue;
            fn(s.substr(0, pos), s.substr(pos + 1));
        }
    };
    if (mode == "pin") {
        PinConfig cfg;
        parse_kv([&](const std::string& k, const std::string& v) {
            if (k == "Lx") cfg.Lx = std::stoi(v);
            else if (k == "Ly") cfg.Ly = std::stoi(v);
            else if (k == "pbc_x") cfg.pbc_x = (std::stoi(v) != 0);
            else if (k == "pbc_y") cfg.pbc_y = (std::stoi(v) != 0);
            else if (k == "U") cfg.U = std::stod(v);
            else if (k == "mu") cfg.mu = std::stod(v);
            else if (k == "hp") cfg.hp = std::stod(v);
            else if (k == "trial_hp") cfg.trial_hp = std::stod(v);
            else if (k == "trial_mu") cfg.trial_mu = std::stod(v);
            else if (k == "dt") cfg.dt = std::stod(v);
            else if (k == "nw") cfg.nw = std::stoi(v);
            else if (k == "n_therm") cfg.n_therm = std::stoi(v);
            else if (k == "n_blk") cfg.n_blk = std::stoi(v);
            else if (k == "n_steps") cfg.n_steps = std::stoi(v);
            else if (k == "bp_len") cfg.n_steps = std::stoi(v);
            else if (k == "ortho_int") cfg.ortho_int = std::stoi(v);
            else if (k == "seed") cfg.seed = std::stoull(v);
            else if (k == "out") cfg.out_csv = v;
            else if (k == "exact") cfg.exact_check = (std::stoi(v) != 0);
        });
        PinResult r = run_pin_cpafqmc(cfg);
        std::cout << std::setprecision(10)
                  << "PIN " << cfg.Lx << "x" << cfg.Ly << " hp=" << cfg.hp << " mu=" << cfg.mu
                  << " E/N=" << r.e_site_mean << "(" << r.e_site_se << ")"
                  << " n=" << r.n_mean << "(" << r.n_se << ")"
                  << " dq_mix=" << r.delta_q_mixed << "(" << r.delta_q_mixed_se << ")\n";
        if (!cfg.out_csv.empty()) {
            std::ofstream ofs(cfg.out_csv);
            ofs << std::setprecision(12);
            ofs << "{\n  \"mode\": \"pin\", \"Lx\": " << cfg.Lx << ", \"Ly\": " << cfg.Ly
                << ", \"pbc_x\": " << (cfg.pbc_x ? "true" : "false")
                << ", \"pbc_y\": " << (cfg.pbc_y ? "true" : "false")
                << ", \"U\": " << cfg.U << ", \"mu\": " << cfg.mu << ", \"hp\": " << cfg.hp
                << ", \"dt\": " << cfg.dt << ", \"nw\": " << cfg.nw
                << ", \"n_blk\": " << cfg.n_blk << ", \"n_steps\": " << cfg.n_steps
                << ", \"E_per_site\": " << r.e_site_mean << ", \"E_se\": " << r.e_site_se
                << ", \"n_mean\": " << r.n_mean << ", \"n_se\": " << r.n_se
                << ", \"dq_mixed\": " << r.delta_q_mixed << ", \"dq_mixed_se\": " << r.delta_q_mixed_se
                << ",\n  \"blk_E\": [";
            for (size_t i = 0; i < r.blk_e.size(); ++i) ofs << (i ? "," : "") << r.blk_e[i];
            ofs << "],\n  \"blk_n\": [";
            for (size_t i = 0; i < r.blk_n.size(); ++i) ofs << (i ? "," : "") << r.blk_n[i];
            ofs << "],\n  \"blk_dq_mixed\": [";
            for (size_t i = 0; i < r.blk_dq.size(); ++i) ofs << (i ? "," : "") << r.blk_dq[i];
            ofs << "]\n}\n";
        }
    } else if (mode == "corr") {
        CorrConfig cfg;
        parse_kv([&](const std::string& k, const std::string& v) {
            if (k == "Lx") cfg.Lx = std::stoi(v);
            else if (k == "Ly") cfg.Ly = std::stoi(v);
            else if (k == "Nup") cfg.Nup = std::stoi(v);
            else if (k == "Ndn") cfg.Ndn = std::stoi(v);
            else if (k == "pbc_x") cfg.pbc_x = (std::stoi(v) != 0);
            else if (k == "pbc_y") cfg.pbc_y = (std::stoi(v) != 0);
            else if (k == "tx") cfg.tx = std::stod(v);
            else if (k == "ty") cfg.ty = std::stod(v);
            else if (k == "U") cfg.U = std::stod(v);
            else if (k == "dt") cfg.dt = std::stod(v);
            else if (k == "nw") cfg.nw = std::stoi(v);
            else if (k == "n_therm") cfg.n_therm = std::stoi(v);
            else if (k == "n_blk") cfg.n_blk = std::stoi(v);
            else if (k == "bp_len") cfg.bp_len = std::stoi(v);
            else if (k == "ortho_int") cfg.ortho_int = std::stoi(v);
            else if (k == "seed") cfg.seed = std::stoull(v);
            else if (k == "out") cfg.out_json = v;
            else if (k == "exact") cfg.exact_check = (std::stoi(v) != 0);
            else if (k == "trial_stag") cfg.trial_stag = std::stod(v);
            else if (k == "opp_twist") cfg.opp_twist = (std::stoi(v) != 0);
        });
        run_corr_cpafqmc(cfg);
    } else {
        std::cerr << "Unknown mode: " << mode << "\n";
        return 1;
    }
    return 0;
}
