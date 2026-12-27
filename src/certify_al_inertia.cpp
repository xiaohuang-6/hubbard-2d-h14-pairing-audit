// Rigorous Shifted-Cholesky + Directed-Rounding Gershgorin Certificate for
// Anderson-Lehmann Open-Cluster Hubbard Lower Bounds (PC-4354, H14).
//
// Compile (NO BLAS/LAPACK needed; strictly IEEE-754 directed rounding):
//   g++ -O2 -fopenmp -frounding-math -ffp-contract=off -std=c++20 src/certify_al_inertia.cpp -o certify_al_inertia -lm
//
// Modes:
//   --gen-shifts <out.json>   : Find strict integer-scaled dyadic shifts s_num
//                               (s_q = s_num / 2^20) via Lanczos for all
//                               open clusters {2x2, 3x2, 4x2, 3x3} and all
//                               sectors Nup <= Ndn, Nup + Ndn <= N_c.
//   --verify <shifts.json>    : ZERO Lanczos. Independently verifies exact
//                               symmetry block-diagonalization (D4/D2 + spin
//                               flip, integer {-1,0,+1} disjoint-support basis),
//                               computes float64 Cholesky factor L of
//                               A = M_alpha - delta * W (delta = 2^-18), and
//                               proves M_alpha > 0 unconditionally via IEEE-754
//                               FE_DOWNWARD/FE_UPWARD residual enclosure and
//                               Gershgorin's circle theorem:
//                                 sum_j |E_{ij}| < delta * w_i   for all i.
//                               Since M_alpha = L L^T + (delta W - E) and
//                               L L^T >= 0 for ANY real matrix L, this proves
//                               lambda_min(H_q) > s_num / 2^20 with zero
//                               external library or Lanczos assumptions.

// Relies on -frounding-math -ffp-contract=off (GCC ignores #pragma STDC FENV_ACCESS).

#include <algorithm>
#include <cassert>
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <random>
#include <sstream>
#include <string>
#include <utility>
#include <vector>
#include <omp.h>

static constexpr int SHIFT_BITS = 20;           // s_q = s_num / 2^20 (exact in double)
static constexpr int64_t DELTA_NUM = 4;         // delta = 4 / 2^20 = 2^-18 (exact in double)
static constexpr double DELTA_DBL = 4.0 / 1048576.0;
static constexpr int64_t SHIFT_DEN = (1LL << SHIFT_BITS); // 1048576
static constexpr int64_t LCM_W = 16;            // max orbit weight w_m <= 16

struct ClusterSpec {
    std::string name;
    int Lx, Ly, q;      // exact integer scaling q so q*tx', q*ty', q*U are integers
    int qtx, qty, qU;   // q*Lx/(Lx-1), q*Ly/(Ly-1), q*4
};

struct SymElem {
    std::vector<int> perm; // new_site = perm[old_site]
    bool spin_flip;
};

static std::vector<SymElem> build_group(int Lx, int Ly, bool with_spin_flip) {
    auto id_p = [&](int x, int y) { return x * Ly + y; };
    auto mk = [&](auto fn, bool sf) {
        SymElem e;
        e.perm.resize(Lx * Ly);
        e.spin_flip = sf;
        for (int x = 0; x < Lx; ++x)
            for (int y = 0; y < Ly; ++y) {
                auto [nx, ny] = fn(x, y);
                e.perm[id_p(x, y)] = id_p(nx, ny);
            }
        return e;
    };
    std::vector<SymElem> g;
    int nsf = with_spin_flip ? 2 : 1;
    for (int f = 0; f < nsf; ++f) {
        bool sf = (f == 1);
        g.push_back(mk([&](int x, int y) { return std::pair{x, y}; }, sf));               // 0: e
        g.push_back(mk([&](int x, int y) { return std::pair{Lx - 1 - x, y}; }, sf));      // 1: sx
        g.push_back(mk([&](int x, int y) { return std::pair{x, Ly - 1 - y}; }, sf));      // 2: sy
        g.push_back(mk([&](int x, int y) { return std::pair{Lx - 1 - x, Ly - 1 - y}; }, sf)); // 3: r2
        if (Lx == Ly) {
            g.push_back(mk([&](int x, int y) { return std::pair{Ly - 1 - y, x}; }, sf));          // 4: r
            g.push_back(mk([&](int x, int y) { return std::pair{y, Lx - 1 - x}; }, sf));          // 5: r3
            g.push_back(mk([&](int x, int y) { return std::pair{Ly - 1 - y, Lx - 1 - x}; }, sf)); // 6: sd
            g.push_back(mk([&](int x, int y) { return std::pair{y, x}; }, sf));                   // 7: sa
        }
    }
    return g;
}

struct IrrepSpec {
    std::string name;
    int mult;
    std::vector<std::pair<int, int>> terms; // (group elem index, coeff in {-1,+1})
};

static std::vector<IrrepSpec> build_irreps(bool is_sq, bool with_sf) {
    std::vector<IrrepSpec> out;
    int ng = is_sq ? 8 : 4;
    auto add_sf = [&](const std::string& nm, int mult, const std::vector<std::pair<int, int>>& sp) {
        if (!with_sf) {
            out.push_back({nm, mult, sp});
        } else {
            for (int cf : {+1, -1}) {
                std::vector<std::pair<int, int>> t = sp;
                for (auto [idx, c] : sp) t.emplace_back(idx + ng, cf * c);
                out.push_back({nm + (cf > 0 ? "_P+" : "_P-"), mult, std::move(t)});
            }
        }
    };
    if (is_sq) {
        // Indices: 0=e, 1=sx, 2=sy, 3=r2, 4=r, 5=r3, 6=sd, 7=sa
        add_sf("A1", 1, {{0,1},{4,1},{3,1},{5,1},{1,1},{2,1},{6,1},{7,1}});
        add_sf("A2", 1, {{0,1},{4,1},{3,1},{5,1},{1,-1},{2,-1},{6,-1},{7,-1}});
        add_sf("B1", 1, {{0,1},{4,-1},{3,1},{5,-1},{1,1},{2,1},{6,-1},{7,-1}});
        add_sf("B2", 1, {{0,1},{4,-1},{3,1},{5,-1},{1,-1},{2,-1},{6,1},{7,1}});
        // Ex: C2 = -1, sx = +1, sy = -1; r maps Ex bijectively onto orthogonal Ey (isospectral!)
        add_sf("Ex", 2, {{0,1},{3,-1},{1,1},{2,-1}});
    } else {
        // D2 indices: 0=e, 1=sx, 2=sy, 3=r2
        add_sf("Ag",  1, {{0,1},{1,1},{2,1},{3,1}});
        add_sf("B1g", 1, {{0,1},{1,1},{2,-1},{3,-1}});
        add_sf("B2g", 1, {{0,1},{1,-1},{2,1},{3,-1}});
        add_sf("B3g", 1, {{0,1},{1,-1},{2,-1},{3,1}});
    }
    return out;
}

static void gen_combos(int n, int k, std::vector<int>& out) {
    out.clear();
    if (k == 0) { out.push_back(0); return; }
    int mask = (1 << k) - 1;
    int limit = 1 << n;
    while (mask < limit) {
        out.push_back(mask);
        int c = mask & -mask;
        int r = mask + c;
        mask = (((r ^ mask) >> 2) / c) | r;
    }
    std::sort(out.begin(), out.end());
}

// Apply site permutation to single-spin bitmask; returns (new_mask, fermion_sign in {-1,+1})
static inline std::pair<int, int> perm_spin(int mask, const std::vector<int>& perm, int N) {
    int pos[16], cnt = 0;
    for (int i = 0; i < N; ++i) {
        if ((mask >> i) & 1) pos[cnt++] = perm[i];
    }
    int inv = 0;
    for (int a = 0; a < cnt; ++a)
        for (int b = a + 1; b < cnt; ++b)
            if (pos[a] > pos[b]) ++inv;
    int nm = 0;
    for (int a = 0; a < cnt; ++a) nm |= (1 << pos[a]);
    return {nm, (inv & 1) ? -1 : 1};
}

struct Bond { int i, j, w; };

static std::vector<Bond> build_bonds(const ClusterSpec& cs) {
    std::vector<Bond> b;
    for (int x = 0; x < cs.Lx; ++x)
        for (int y = 0; y < cs.Ly; ++y) {
            int i = x * cs.Ly + y;
            if (x + 1 < cs.Lx) b.push_back({i, (x + 1) * cs.Ly + y, -cs.qtx});
            if (y + 1 < cs.Ly) b.push_back({i, x * cs.Ly + (y + 1), -cs.qty});
        }
    return b;
}

struct HopEntry { int dst, val; };

static std::vector<std::vector<HopEntry>> build_one_body(
    const std::vector<int>& states, const std::vector<int>& idx_map, const std::vector<Bond>& bonds) {
    std::vector<std::vector<HopEntry>> adj(states.size());
    for (size_t col = 0; col < states.size(); ++col) {
        int st = states[col];
        for (const auto& bd : bonds) {
            for (int dir = 0; dir < 2; ++dir) {
                int a = dir ? bd.j : bd.i;
                int b = dir ? bd.i : bd.j;
                if (((st >> b) & 1) && !((st >> a) & 1)) {
                    int lo = std::min(a, b), hi = std::max(a, b);
                    int between = st & (((1 << hi) - 1) ^ ((1 << (lo + 1)) - 1));
                    int sgn = (__builtin_popcount(between) & 1) ? -1 : 1;
                    int nst = st ^ (1 << a) ^ (1 << b);
                    adj[col].push_back({idx_map[nst], sgn * bd.w});
                }
            }
        }
    }
    return adj;
}

struct BasisCol {
    std::vector<std::pair<int, int>> nz; // (state_idx, coeff in {-1,+1})
    int w;                               // ||v||^2 = nz.size()
};

// Verify A (n x n row-major, exact) is SPD via float64 Cholesky + IEEE-754
// FE_DOWNWARD / FE_UPWARD residual enclosure + Gershgorin theorem.
// Returns (ok, max_gershgorin_ratio, max_row_err).
static std::tuple<bool, double, double> certify_block_spd(
    int n, const std::vector<double>& A, const std::vector<int>& w_col) {
    if (n == 0) return {true, 0.0, 0.0};
    // 1. Untrusted float64 Cholesky: compute lower-triangular L (row-major) s.t. A ~ L L^T
    std::fesetround(FE_TONEAREST);
    std::vector<double> L(static_cast<size_t>(n) * n, 0.0);
    for (int i = 0; i < n; ++i) {
        double* Li = &L[static_cast<size_t>(i) * n];
        for (int j = 0; j < i; ++j) {
            const double* Lj = &L[static_cast<size_t>(j) * n];
            double sum = A[static_cast<size_t>(i) * n + j];
            for (int k = 0; k < j; ++k) sum -= Li[k] * Lj[k];
            double val = sum / Lj[j];
            if (!std::isfinite(val)) return {false, 1e99, 1e99};
            Li[j] = val;
        }
        double sum = A[static_cast<size_t>(i) * n + i];
        for (int k = 0; k < i; ++k) sum -= Li[k] * Li[k];
        if (!(sum > 0.0) || !std::isfinite(sum)) return {false, 1e99, 1e99};
        Li[i] = std::sqrt(sum);
    }

    // 2. Rigorous directed-rounding verification of E = L L^T - A!
    //    For every 0 <= i <= j < n:
    //      lo <= sum_{k=0}^i L[i,k]*L[j,k] <= hi
    //      e_ij = max_up(hi - A_ij, A_ij - lo) >= |E_ij|
    //    Check Gershgorin condition: sum_j e_ij < DELTA_DBL * w_col[i] for all i!
    int nthr = omp_get_max_threads();
    std::vector<std::vector<double>> t_err(nthr, std::vector<double>(n, 0.0));
    bool bad = false;

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        auto& rerr = t_err[tid];
        #pragma omp for schedule(dynamic, 16)
        for (int i = 0; i < n; ++i) {
            if (bad) continue;
            const double* Li = &L[static_cast<size_t>(i) * n];
            for (int j = i; j < n; ++j) {
                const double* Lj = &L[static_cast<size_t>(j) * n];
                std::fesetround(FE_DOWNWARD);
                double lo = 0.0;
                for (int k = 0; k <= i; ++k) lo += Li[k] * Lj[k];
                std::fesetround(FE_UPWARD);
                double hi = 0.0;
                for (int k = 0; k <= i; ++k) hi += Li[k] * Lj[k];
                double aij = A[static_cast<size_t>(i) * n + j];
                double d1 = hi - aij;
                double d2 = aij - lo;
                double eij = (d1 > d2) ? d1 : d2;
                if (!std::isfinite(lo) || !std::isfinite(hi) || !std::isfinite(eij)) {
                    #pragma omp atomic write
                    bad = true;
                    break;
                }
                rerr[i] += eij;
                if (j != i) rerr[j] += eij;
            }
        }
        std::fesetround(FE_TONEAREST);
    }
    if (bad) return {false, 1e99, 1e99};

    std::fesetround(FE_UPWARD);
    double max_ratio = 0.0, max_rerr = 0.0;
    bool ok = true;
    for (int i = 0; i < n; ++i) {
        double tot = 0.0;
        for (int t = 0; t < nthr; ++t) tot += t_err[t][i];
        double diag_margin = DELTA_DBL * static_cast<double>(w_col[i]);
        double ratio = tot / diag_margin;
        if (!std::isfinite(tot) || !(tot < diag_margin)) ok = false;
        if (tot > max_rerr) max_rerr = tot;
        if (ratio > max_ratio) max_ratio = ratio;
    }
    std::fesetround(FE_TONEAREST);
    return {ok, max_ratio, max_rerr};
}

// Build exact symmetry blocks for sector (Nup, Ndn), verify exact commutation
// & completeness, and either run Lanczos (--gen-shifts) or certify SPD (--verify).
struct SectorResult {
    int Nup, Ndn, dim;
    int64_t s_num;
    double e_lanczos;
    bool ok;
    double max_ratio, max_rerr;
    int max_block_dim, n_blocks;
};

static double lanczos_min_eig(int n, const std::vector<double>& M, const std::vector<int>& w_col) {
    if (n == 0) return 1e99;
    if (n == 1) return M[0] / w_col[0];
    // Symmetric generalized Lanczos on W^{-1/2} M W^{-1/2}
    std::vector<double> invsw(n);
    for (int i = 0; i < n; ++i) invsw[i] = 1.0 / std::sqrt(static_cast<double>(w_col[i]));
    if (n <= 40) {
        // Power iteration on shifted matrix
        std::vector<double> H(static_cast<size_t>(n) * n);
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
                H[static_cast<size_t>(i) * n + j] = M[static_cast<size_t>(i) * n + j] * invsw[i] * invsw[j];
        // Simple Jacobi eigensolver for tiny n <= 40
        for (int it = 0; it < 200 * n; ++it) {
            int p = 0, q = 1;
            double mx = 0.0;
            for (int i = 0; i < n; ++i)
                for (int j = i + 1; j < n; ++j) {
                    double v = std::abs(H[static_cast<size_t>(i) * n + j]);
                    if (v > mx) { mx = v; p = i; q = j; }
                }
            if (mx < 1e-13) break;
            double app = H[static_cast<size_t>(p) * n + p];
            double aqq = H[static_cast<size_t>(q) * n + q];
            double apq = H[static_cast<size_t>(p) * n + q];
            double tau = (aqq - app) / (2.0 * apq);
            double t = (tau >= 0 ? 1.0 : -1.0) / (std::abs(tau) + std::sqrt(1.0 + tau * tau));
            double c = 1.0 / std::sqrt(1.0 + t * t), s = t * c;
            H[static_cast<size_t>(p) * n + p] = app - t * apq;
            H[static_cast<size_t>(q) * n + q] = aqq + t * apq;
            H[static_cast<size_t>(p) * n + q] = H[static_cast<size_t>(q) * n + p] = 0.0;
            for (int k = 0; k < n; ++k) {
                if (k == p || k == q) continue;
                double hkp = H[static_cast<size_t>(k) * n + p];
                double hkq = H[static_cast<size_t>(k) * n + q];
                H[static_cast<size_t>(k) * n + p] = H[static_cast<size_t>(p) * n + k] = c * hkp - s * hkq;
                H[static_cast<size_t>(k) * n + q] = H[static_cast<size_t>(q) * n + k] = s * hkp + c * hkq;
            }
        }
        double mn = H[0];
        for (int i = 1; i < n; ++i) mn = std::min(mn, H[static_cast<size_t>(i) * n + i]);
        return mn;
    }
    // Check Lanczos convergence using up to 160 steps with full reorthogonalization
    int steps = std::min(n, 160);
    std::vector<std::vector<double>> V;
    std::vector<double> alpha(steps), beta(steps, 0.0);
    std::vector<double> v0(n);
    std::mt19937_64 rng(12345ULL + n);
    std::normal_distribution<double> nd(0.0, 1.0);
    double nrm = 0.0;
    for (int i = 0; i < n; ++i) { v0[i] = nd(rng); nrm += v0[i] * v0[i]; }
    nrm = std::sqrt(nrm);
    for (int i = 0; i < n; ++i) v0[i] /= nrm;
    V.push_back(v0);
    int used = 0;
    for (int s = 0; s < steps; ++s) {
        std::vector<double> w(n, 0.0);
        const auto& vs = V[s];
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < n; ++i) {
            const double* Mi = &M[static_cast<size_t>(i) * n];
            double acc = 0.0;
            for (int j = 0; j < n; ++j) acc += Mi[j] * (invsw[j] * vs[j]);
            w[i] = invsw[i] * acc;
        }
        if (s > 0) for (int i = 0; i < n; ++i) w[i] -= beta[s - 1] * V[s - 1][i];
        double a = 0.0;
        for (int i = 0; i < n; ++i) a += vs[i] * w[i];
        alpha[s] = a;
        for (int i = 0; i < n; ++i) w[i] -= a * vs[i];
        // Full reorthogonalization
        for (int p = 0; p <= s; ++p) {
            double dot = 0.0;
            for (int i = 0; i < n; ++i) dot += V[p][i] * w[i];
            for (int i = 0; i < n; ++i) w[i] -= dot * V[p][i];
        }
        double b = 0.0;
        for (int i = 0; i < n; ++i) b += w[i] * w[i];
        b = std::sqrt(b);
        used = s + 1;
        if (b < 1e-12 || s + 1 == steps) break;
        beta[s] = b;
        for (int i = 0; i < n; ++i) w[i] /= b;
        V.push_back(std::move(w));
    }
    // Tridiagonal Sturm bisection for smallest eigenvalue of T (used x used)
    double lo = alpha[0] - (used > 1 ? std::abs(beta[0]) : 0.0);
    double hi = alpha[0] + (used > 1 ? std::abs(beta[0]) : 0.0);
    for (int i = 0; i < used; ++i) {
        double rad = (i > 0 ? std::abs(beta[i - 1]) : 0.0) + (i + 1 < used ? std::abs(beta[i]) : 0.0);
        lo = std::min(lo, alpha[i] - rad);
        hi = std::max(hi, alpha[i] + rad);
    }
    auto count_neg = [&](double lam) {
        int neg = 0;
        double d = alpha[0] - lam;
        if (d < 0.0) ++neg;
        for (int i = 1; i < used; ++i) {
            if (std::abs(d) < 1e-30) d = -1e-30;
            d = (alpha[i] - lam) - (beta[i - 1] * beta[i - 1]) / d;
            if (d < 0.0) ++neg;
        }
        return neg;
    };
    for (int it = 0; it < 100; ++it) {
        double mid = 0.5 * (lo + hi);
        if (count_neg(mid) >= 1) hi = mid;
        else lo = mid;
    }
    return 0.5 * (lo + hi);
}

static SectorResult process_sector(const ClusterSpec& cs, int Nup, int Ndn, bool gen_mode, int64_t shift_in) {
    int N = cs.Lx * cs.Ly;
    bool is_sq = (cs.Lx == cs.Ly);
    bool with_sf = (Nup == Ndn);
    std::vector<int> up_s, dn_s;
    gen_combos(N, Nup, up_s);
    gen_combos(N, Ndn, dn_s);
    int du = static_cast<int>(up_s.size()), dd = static_cast<int>(dn_s.size());
    int dim = du * dd;
    std::vector<int> up_idx(1 << N, -1), dn_idx(1 << N, -1);
    for (int i = 0; i < du; ++i) up_idx[up_s[i]] = i;
    for (int i = 0; i < dd; ++i) dn_idx[dn_s[i]] = i;

    auto bonds = build_bonds(cs);
    auto adj_u = build_one_body(up_s, up_idx, bonds);
    auto adj_d = build_one_body(dn_s, dn_idx, bonds);

    auto sym = build_group(cs.Lx, cs.Ly, with_sf);
    auto irreps = build_irreps(is_sq, with_sf);

    // Precompute permutation maps on single-spin states for each spatial symmetry element
    int nsp = is_sq ? 8 : 4;
    std::vector<std::vector<std::pair<int, int>>> p_up(nsp), p_dn(nsp);
    for (int g = 0; g < nsp; ++g) {
        p_up[g].resize(du);
        for (int i = 0; i < du; ++i) {
            auto [nm, sg] = perm_spin(up_s[i], sym[g].perm, N);
            p_up[g][i] = {up_idx[nm], sg};
        }
        if (with_sf) {
            p_dn[g] = p_up[g];
        } else {
            p_dn[g].resize(dd);
            for (int i = 0; i < dd; ++i) {
                auto [nm, sg] = perm_spin(dn_s[i], sym[g].perm, N);
                p_dn[g][i] = {dn_idx[nm], sg};
            }
        }
    }

    auto apply_sym = [&](int gidx, int state) -> std::pair<int, int> {
        int iu = state / dd, id = state % dd;
        const auto& se = sym[gidx];
        int pg = gidx % nsp;
        if (!se.spin_flip) {
            auto [nu, su] = p_up[pg][iu];
            auto [nd, sd] = p_dn[pg][id];
            return {nu * dd + nd, su * sd};
        } else {
            // spin_flip only when with_sf == true (du == dd, p_up == p_dn)
            auto [nu, su] = p_up[pg][id];
            auto [nd, sd] = p_up[pg][iu];
            return {nu * dd + nd, su * sd};
        }
    };

    // Diagonal interaction integer array
    std::vector<int64_t> diag(dim);
    for (int iu = 0; iu < du; ++iu)
        for (int id = 0; id < dd; ++id)
            diag[iu * dd + id] = static_cast<int64_t>(cs.qU) * __builtin_popcount(up_s[iu] & dn_s[id]);

    // Exact action of H_q on a single Fock basis state (appends (dst, val))
    auto hq_col = [&](int st, std::vector<std::pair<int, int64_t>>& out) {
        out.clear();
        int iu = st / dd, id = st % dd;
        out.push_back({st, diag[st]});
        for (const auto& he : adj_u[iu]) out.push_back({he.dst * dd + id, he.val});
        for (const auto& he : adj_d[id]) out.push_back({iu * dd + he.dst, he.val});
    };

    // Verify group generators commute with H_q and satisfy unitary group relations on ALL states
    {
        std::vector<int> gens = is_sq ? std::vector<int>{1, 4} : std::vector<int>{1, 2};
        if (with_sf) gens.push_back(nsp);
        std::vector<std::pair<int, int64_t>> col0, col1;
        std::map<int, int64_t> m0, m1;
        for (int st = 0; st < dim; ++st) {
            hq_col(st, col0);
            for (int g : gens) {
                auto [gst, gsgn] = apply_sym(g, st);
                hq_col(gst, col1);
                m0.clear(); m1.clear();
                for (auto [dst, v] : col0) {
                    auto [gd, ds] = apply_sym(g, dst);
                    m0[gd] += v * ds;
                }
                for (auto [dst, v] : col1) m1[dst] += v * gsgn;
                assert(m0 == m1);
            }
            // Check generator algebra: sx^2=+I, r^4=+I, sy^2=+I, r*sx=sy*r, Ps^2=+I, Ps commutes with spatial gens
            auto [s1, sg1] = apply_sym(1, st);
            auto [s2, sg2] = apply_sym(1, s1);
            assert(s2 == st && sg1 * sg2 == 1);
            auto [y1, yg1] = apply_sym(2, st);
            auto [y2, yg2] = apply_sym(2, y1);
            assert(y2 == st && yg1 * yg2 == 1);
            if (is_sq) {
                auto [a1, ag1] = apply_sym(4, st);
                auto [a2, ag2] = apply_sym(4, a1);
                auto [a3, ag3] = apply_sym(4, a2);
                auto [a4, ag4] = apply_sym(4, a3);
                assert(a4 == st && ag1 * ag2 * ag3 * ag4 == 1);
                // r2 == r^2
                auto [r2s, r2g] = apply_sym(3, st);
                assert(a2 == r2s && ag1 * ag2 == r2g);
                // r * sx == sy * r
                auto [rsx, rsxg] = apply_sym(4, s1);
                auto [syr, syrg] = apply_sym(2, a1);
                assert(rsx == syr && sg1 * rsxg == ag1 * syrg);
            } else {
                // r2 == sx * sy
                auto [r2s, r2g] = apply_sym(3, st);
                auto [sxy, sxyg] = apply_sym(1, y1);
                assert(r2s == sxy && r2g == yg1 * sxyg);
            }
            if (with_sf) {
                auto [p1, pg1] = apply_sym(nsp, st);
                auto [p2, pg2] = apply_sym(nsp, p1);
                assert(p2 == st && pg1 * pg2 == 1);
                for (int g : gens) {
                    if (g == nsp) continue;
                    auto [gs, gsg] = apply_sym(g, st);
                    auto [pgs, pgsg] = apply_sym(nsp, gs);
                    auto [gps, gpsg] = apply_sym(g, p1);
                    assert(pgs == gps && gsg * pgsg == pg1 * gpsg);
                }
            }
        }
    }

    // Build all symmetry blocks & verify exact completeness, orthogonality & subspace invariance!
    int total_dim = 0;
    double best_e = 1e99;
    bool all_ok = true;
    double max_ratio = 0.0, max_rerr = 0.0;
    int max_bdim = 0, n_blocks = 0;

    for (const auto& ir : irreps) {
        std::vector<uint8_t> claimed(dim, 0);
        std::vector<BasisCol> cols;
        std::map<int, int> acc;
        for (int st = 0; st < dim; ++st) {
            if (claimed[st]) continue;
            acc.clear();
            for (auto [gi, cg] : ir.terms) {
                auto [dst, sgn] = apply_sym(gi, st);
                acc[dst] += cg * sgn;
            }
            BasisCol bc;
            int mag = 0;
            for (auto [dst, v] : acc) {
                if (v == 0) continue;
                int av = std::abs(v);
                if (mag == 0) mag = av;
                assert(av == mag); // must be uniform magnitude on orbit
                bc.nz.emplace_back(dst, v > 0 ? 1 : -1);
            }
            if (bc.nz.empty()) continue;
            bc.w = static_cast<int>(bc.nz.size());
            assert(LCM_W % bc.w == 0);
            for (auto [dst, c] : bc.nz) {
                assert(!claimed[dst]); // exact disjoint support => exact orthogonality!
                claimed[dst] = 1;
            }
            cols.push_back(std::move(bc));
        }
        int bn = static_cast<int>(cols.size());
        total_dim += ir.mult * bn;
        if (bn == 0) continue;
        ++n_blocks;
        if (bn > max_bdim) max_bdim = bn;

        // Map each Fock state in this block to (col_idx, coeff)
        std::vector<int> state_col(dim, -1);
        std::vector<int8_t> state_sgn(dim, 0);
        for (int c = 0; c < bn; ++c)
            for (auto [st, sgn] : cols[c].nz) {
                state_col[st] = c;
                state_sgn[st] = static_cast<int8_t>(sgn);
            }

        // If square Ex irrep, verify r(Ex) is strictly orthogonal to Ex (since r*sx = sy*r,
        // r(Ex) lies in Ey with eigenvalues r2=-1, sx=-1, sy=+1, isospectral with Ex).
        if (is_sq && (ir.name.rfind("Ex", 0) == 0)) {
            std::map<int, int> ip;
            for (const auto& bc : cols) {
                ip.clear();
                for (auto [dst, c] : bc.nz) {
                    auto [rdst, rsgn] = apply_sym(4, dst);
                    int tc = state_col[rdst];
                    if (tc >= 0) ip[tc] += c * rsgn * static_cast<int>(state_sgn[rdst]);
                }
                for (auto [tc, dot] : ip) assert(dot == 0);
            }
        }

        // Verify every basis vector has exact target symmetry eigenvalues (proving mutual orthogonality of distinct irreps)
        auto check_ev = [&](int gidx, int target_eig) {
            for (const auto& bc : cols) {
                for (auto [st, sgn] : bc.nz) {
                    auto [dst, dsgn] = apply_sym(gidx, st);
                    assert(state_col[dst] == state_col[st]);
                    assert(static_cast<int>(state_sgn[dst]) == target_eig * sgn * dsgn);
                }
            }
        };
        if (is_sq) {
            if (ir.name.rfind("A1", 0) == 0) { check_ev(4, +1); check_ev(1, +1); }
            else if (ir.name.rfind("A2", 0) == 0) { check_ev(4, +1); check_ev(1, -1); }
            else if (ir.name.rfind("B1", 0) == 0) { check_ev(4, -1); check_ev(1, +1); }
            else if (ir.name.rfind("B2", 0) == 0) { check_ev(4, -1); check_ev(1, -1); }
            else if (ir.name.rfind("Ex", 0) == 0) { check_ev(3, -1); check_ev(1, +1); check_ev(2, -1); }
            else { assert(false); }
        } else {
            if (ir.name.rfind("Ag", 0) == 0) { check_ev(1, +1); check_ev(2, +1); }
            else if (ir.name.rfind("B1g", 0) == 0) { check_ev(1, +1); check_ev(2, -1); }
            else if (ir.name.rfind("B2g", 0) == 0) { check_ev(1, -1); check_ev(2, +1); }
            else if (ir.name.rfind("B3g", 0) == 0) { check_ev(1, -1); check_ev(2, -1); }
            else { assert(false); }
        }
        if (with_sf) {
            if (ir.name.find("_P+") != std::string::npos) check_ev(nsp, +1);
            else if (ir.name.find("_P-") != std::string::npos) check_ev(nsp, -1);
            else assert(false);
        }

        // Build exact integer matrix B^T H_q B and verify ZERO leakage out of span(B)!
        std::vector<double> M_int(static_cast<size_t>(bn) * bn, 0.0);
        std::vector<int> w_col(bn);
        for (int c = 0; c < bn; ++c) w_col[c] = cols[c].w;

        bool leak_ok = true;
        #pragma omp parallel
        {
            std::vector<std::pair<int, int64_t>> hcol;
            std::map<int, int64_t> hv;
            std::map<int, int64_t> proj;
            #pragma omp for schedule(static)
            for (int c = 0; c < bn; ++c) {
                hv.clear();
                for (auto [st, sgn] : cols[c].nz) {
                    hq_col(st, hcol);
                    for (auto [dst, v] : hcol) hv[dst] += v * sgn;
                }
                // Check exact integer norm squared of H_q v_c vs projection onto span(B)
                int64_t norm2_full = 0;
                proj.clear();
                for (auto [dst, v] : hv) {
                    if (v == 0) continue;
                    norm2_full += v * v;
                    int tc = state_col[dst];
                    if (tc < 0) {
                        #pragma omp atomic write
                        leak_ok = false;
                    } else {
                        proj[tc] += v * state_sgn[dst];
                    }
                }
                int64_t norm2_proj_scaled = 0;
                for (auto [tc, pv] : proj) {
                    if (std::abs(pv) >= (1LL << 30)) {
                        #pragma omp atomic write
                        leak_ok = false;
                    }
                    M_int[static_cast<size_t>(tc) * bn + c] = static_cast<double>(pv);
                    norm2_proj_scaled += (LCM_W / w_col[tc]) * pv * pv;
                }
                if (LCM_W * norm2_full != norm2_proj_scaled) {
                    #pragma omp atomic write
                    leak_ok = false;
                }
            }
        }
        assert(leak_ok);
        // Verify exact symmetry M_int == M_int^T
        for (int i = 0; i < bn; ++i)
            for (int j = i + 1; j < bn; ++j)
                assert(M_int[static_cast<size_t>(i) * bn + j] == M_int[static_cast<size_t>(j) * bn + i]);

        if (gen_mode) {
            double ev = lanczos_min_eig(bn, M_int, w_col);
            if (ev < best_e) best_e = ev;
        } else {
            // Exact representability guard: M_int[i,i]*2^20 - (shift_in + DELTA_NUM)*w_col[i] < 2^52
            assert(std::abs(shift_in + DELTA_NUM) < (1LL << 32));
            std::vector<double> A = M_int;
            for (int i = 0; i < bn; ++i) {
                int64_t mii = static_cast<int64_t>(std::llround(M_int[static_cast<size_t>(i) * bn + i]));
                assert(static_cast<double>(mii) == M_int[static_cast<size_t>(i) * bn + i]);
                assert(std::abs(mii) < (1LL << 31));
                int64_t num = mii * SHIFT_DEN - (shift_in + DELTA_NUM) * static_cast<int64_t>(w_col[i]);
                assert(std::abs(num) < (1LL << 52));
                A[static_cast<size_t>(i) * bn + i] = std::ldexp(static_cast<double>(num), -SHIFT_BITS);
            }
            auto [ok, ratio, rerr] = certify_block_spd(bn, A, w_col);
            if (!ok) all_ok = false;
            if (ratio > max_ratio) max_ratio = ratio;
            if (rerr > max_rerr) max_rerr = rerr;
        }
    }
    assert(total_dim == dim); // exact completeness proof!

    SectorResult sr{};
    sr.Nup = Nup; sr.Ndn = Ndn; sr.dim = dim;
    sr.ok = all_ok; sr.max_ratio = max_ratio; sr.max_rerr = max_rerr;
    sr.max_block_dim = max_bdim; sr.n_blocks = n_blocks;
    if (gen_mode) {
        // Leave 1e-5 margin below Lanczos estimate (strictly > DELTA_DBL = 3.81e-6)
        sr.e_lanczos = best_e;
        sr.s_num = static_cast<int64_t>(std::floor((best_e - 1.0e-5) * static_cast<double>(SHIFT_DEN)));
    } else {
        sr.s_num = shift_in;
    }
    return sr;
}

static std::vector<ClusterSpec> get_clusters() {
    return {
        {"2x2", 2, 2, 1, 2, 2, 4},
        {"3x2", 3, 2, 2, 3, 4, 8},
        {"4x2", 4, 2, 3, 4, 6, 12},
        {"3x3", 3, 3, 2, 3, 3, 8},
    };
}

// Minimal parser for our flat shifts JSON: {"2x2":{"0,0":0,...}, ...}
static std::map<std::string, std::map<std::pair<int, int>, int64_t>> parse_shifts(const std::string& path) {
    std::ifstream ifs(path);
    assert(ifs.good());
    std::string txt((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
    std::map<std::string, std::map<std::pair<int, int>, int64_t>> out;
    size_t pos = 0;
    auto skip_ws = [&]() { while (pos < txt.size() && std::isspace(txt[pos])) ++pos; };
    auto read_str = [&]() {
        skip_ws(); assert(txt[pos] == '"'); ++pos;
        size_t s = pos;
        while (txt[pos] != '"') ++pos;
        std::string r = txt.substr(s, pos - s); ++pos; return r;
    };
    auto read_int = [&]() {
        skip_ws(); size_t s = pos;
        if (txt[pos] == '-') ++pos;
        while (pos < txt.size() && std::isdigit(txt[pos])) ++pos;
        return std::stoll(txt.substr(s, pos - s));
    };
    skip_ws(); assert(txt[pos] == '{'); ++pos;
    while (true) {
        skip_ws();
        if (txt[pos] == '}') break;
        std::string key = read_str();
        skip_ws(); assert(txt[pos] == ':'); ++pos;
        skip_ws();
        if (key == "shift_bits") { assert(read_int() == SHIFT_BITS); }
        else if (key == "delta_num") { assert(read_int() == DELTA_NUM); }
        else if (txt[pos] == '{') {
            ++pos;
            std::map<std::pair<int, int>, int64_t> mp;
            while (true) {
                skip_ws();
                if (txt[pos] == '}') { ++pos; break; }
                std::string sk = read_str();
                size_t cm = sk.find(',');
                int nu = std::stoi(sk.substr(0, cm));
                int nd = std::stoi(sk.substr(cm + 1));
                skip_ws(); assert(txt[pos] == ':'); ++pos;
                mp[{nu, nd}] = read_int();
                skip_ws();
                if (txt[pos] == ',') ++pos;
            }
            out[key] = std::move(mp);
        } else {
            // skip string/number value
            if (txt[pos] == '"') (void)read_str();
            else (void)read_int();
        }
        skip_ws();
        if (txt[pos] == ',') ++pos;
    }
    return out;
}

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "Usage: certify_al_inertia <--gen-shifts|--verify> <shifts.json>\n";
        return 1;
    }
    std::string mode = argv[1];
    std::string path = argv[2];
    auto clusters = get_clusters();

    if (mode == "--gen-shifts") {
        std::ofstream ofs(path);
        ofs << "{\n  \"shift_bits\": " << SHIFT_BITS << ",\n  \"delta_num\": " << DELTA_NUM;
        for (const auto& cs : clusters) {
            int Nc = cs.Lx * cs.Ly;
            ofs << ",\n  \"" << cs.name << "\": {";
            bool first = true;
            for (int nu = 0; nu <= Nc; ++nu) {
                for (int nd = nu; nd <= Nc; ++nd) {
                    if (nu + nd > Nc) continue;
                    auto sr = process_sector(cs, nu, nd, true, 0);
                    ofs << (first ? "" : ",") << "\n    \"" << nu << "," << nd << "\": " << sr.s_num;
                    first = false;
                    std::cout << "GEN " << cs.name << " (" << nu << "," << nd << ") dim=" << sr.dim
                              << " max_blk=" << sr.max_block_dim << " E_q=" << std::setprecision(10)
                              << sr.e_lanczos << " s_num=" << sr.s_num << "\n" << std::flush;
                }
            }
            ofs << "\n  }";
        }
        ofs << "\n}\n";
        std::cout << "WROTE " << path << "\n";
        return 0;
    } else if (mode == "--verify") {
        auto shifts = parse_shifts(path);
        double global_max_ratio = 0.0;
        int total_sectors = 0, total_blocks = 0;
        for (const auto& cs : clusters) {
            int Nc = cs.Lx * cs.Ly;
            auto it = shifts.find(cs.name);
            assert(it != shifts.end());
            double cl_max_ratio = 0.0;
            int cl_max_blk = 0;
            for (int nu = 0; nu <= Nc; ++nu) {
                for (int nd = nu; nd <= Nc; ++nd) {
                    if (nu + nd > Nc) continue;
                    auto sit = it->second.find({nu, nd});
                    assert(sit != it->second.end());
                    auto sr = process_sector(cs, nu, nd, false, sit->second);
                    if (!sr.ok) {
                        std::cerr << "FAIL " << cs.name << " (" << nu << "," << nd
                                  << ") max_ratio=" << sr.max_ratio << "\n";
                        return 2;
                    }
                    ++total_sectors;
                    total_blocks += sr.n_blocks;
                    if (sr.max_ratio > cl_max_ratio) cl_max_ratio = sr.max_ratio;
                    if (sr.max_ratio > global_max_ratio) global_max_ratio = sr.max_ratio;
                    if (sr.max_block_dim > cl_max_blk) cl_max_blk = sr.max_block_dim;
                }
            }
            std::cout << "CERTIFIED_CLUSTER " << cs.name << " q=" << cs.q
                      << " max_blk=" << cl_max_blk
                      << " max_gersh_ratio=" << std::scientific << std::setprecision(3) << cl_max_ratio << "\n"
                      << std::flush;
        }
        std::cout << "ALL_AL_SECTORS_CERTIFIED sectors=" << total_sectors
                  << " blocks=" << total_blocks
                  << " max_gersh_ratio=" << std::scientific << std::setprecision(3) << global_max_ratio << "\n";
        return 0;
    }
    std::cerr << "Unknown mode: " << mode << "\n";
    return 1;
}
