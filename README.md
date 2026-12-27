# PC-4354 (H14): Normalization Audit, Exact Open-Shell Theorem, Certified Bounds, and Matched CP-AFQMC Study

This repository accompanies our **partial result** submission to OpenRSI Physics Commons problem **PC-4354** (`H14` — *Weaker repulsion: U = 4, doping 1/6*, $t = 1, t' = 0, U = 4, n = 5/6$).

## Verification

Run inside the repository root (with `g++` C++20/OpenMP and Python 3.13 + `numpy`, `scipy`, `sympy`, `python-flint`):

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
PYTHONDONTWRITEBYTECODE=1 python3 tamper_test.py
```

`verify.sh` compiles `src/certify_al_inertia.cpp` into a temporary directory (zero binaries committed, zero BLAS/LAPACK, zero Lanczos in `--verify`) and certifies all **80 sectors / 378 exact symmetry blocks** across open $\{2\times 2, 3\times 2, 4\times 2, 3\times 3\}$ Anderson–Lehmann clusters via shifted Cholesky + IEEE-754 directed-rounding Gershgorin positivity (`max_gersh_ratio = 7.940e-7`), then runs `verify_h14.py` to re-verify exact `Fraction` Anderson–Lehmann lower bounds (including exact spin-flip and bipartite particle-hole symmetry, yielding $3\times 3$ $e_{\mathrm{lo}} > -203257200799/147456000000 \approx -1.37842611$, safe floor `-1.378427`), the exact $\mathbb{Q}(\sqrt{3})$ open-shell theorem (strictly restricted to the $S = 0, K = 0$ singlet zero-momentum sector, including the full 16-state $S_z = 0$ decomposition showing 7 states at $8U/N$), operator-normalization dictionary (`PC-4354 = Qin = sqrt(2) * Roth` on tori and `(21/24)^2` matched cylinder factor), exact commutator norm bounds, closed-form kinetic-constrained $d$-wave ceiling, 60-dps BCS equivalence and chemical-potential shift audit, Qin et al. Fig. 13c WLS reproduction, opposite-spin twist catalog preservation of $(\mathbf{k}, -\mathbf{k})$ pairing, and raw CP-AFQMC block-measurement statistics. Two consecutive runs match `check_output.txt` byte-for-byte.

### Revision-2 Certificate Upgrade (`8110962347`)

- **Shifted-Cholesky + directed-rounding Gershgorin certification of all Anderson–Lehmann clusters (`2×2`, `3×2`, `4×2`, `3×3`):** Replaced the old Lanczos-residual lower-bound heuristic (invalid for certifying absence of lower eigenvalues when $\dim > 250$) with `src/certify_al_inertia.cpp` (`-O2 -fopenmp -frounding-math -ffp-contract=off -std=c++20`, zero Lanczos in `--verify`, zero external libraries), proving $\lambda_{\min}(H_q) > s_{\mathrm{num}} / 2^{20}$ across all **80 sectors / 378 blocks** (`max_gersh_ratio = 7.940e-7 < 1`). `certs/al_inertia_shifts.json` stores the certified dyadic shifts, and `verify_h14.py` computes exact `Fraction` bounds (`3×3`: $-203257200799/147456000000 \approx -1.37842611$, safe 6-decimal floor `-1.378427`). Added tamper tests 23–25 (`25/25` rejected, including direct C++ rejection when `3×3` `(4,5)` shift is bumped upward by `+32/2^20`). Clarified `4×3` PBC ED as a numerical Lanczos benchmark (residual `2.29e-14`), not a certified lower bound.

### Revision-1 Caveats & Corrections

- **Theorem 2 sector restriction:** Restricted strictly to the $S = 0, K = 0$ sector; we do not claim $|\psi_d\rangle$ is the unrestricted $U \to 0^+$ ground state (6 spin-triplet states in $S_z = 0$ share the lowest level $8U/N$).
- **`6×6` twist `(π/2, π/2)`:** Equal-spin twist files (`6x6_T25_*.json`) were withdrawn and replaced with uniform-gauge opposite-spin twists (`6x6_oppT25_*.json`, `(±π/2, ±π/2)`), reversing the spurious negative $Q_L$ (`Q_L = +1.95(10)×10⁻⁴` at `Δτ = 0.05`, `+2.18(12)×10⁻⁴` at `Δτ = 0.025`; `2 C_p^{Roth} = P_conn` after fixing `F G_T F†`).
- **CP-AFQMC ED benchmarks (not "ED-validated"):** `proof.md` §6.1 explicitly reports all discrepancies between CP-AFQMC and exact ED (e.g., `4×2` pairing-field `dq_mix` `~19–20%` below exact due to mixed-estimator bias; `4×3` cylinder matched `P_L^{PC}` `0.02322(60)` vs `0.02661`, `-12.7%`; `4×3` PBC `E/N` `+0.00646`, `35.9σ`). Free-branching (`exact=1`) checks match ED within `0.9–1.8σ` in both `corr` and fixed `pin` modes (`wk.ov *= r_ch / pref`). Original `data/prod_pin/` runs predate the `wk.ov` fix and are labeled accordingly alongside fixed-code spot checks in `proof.md` §6.3.
- **Reference fix:** Removed bogus `Comm. Math. Phys. 163, 475 (1994)` and cited T. Koma and H. Tasaki, *J. Stat. Phys.* **76**, 745–803 (1994) (`DOI: 10.1007/BF02188685`, `arXiv:cond-mat/9708132`).

## License

Code is licensed under Apache-2.0; text, proofs, and data certificates are licensed under CC BY 4.0.
