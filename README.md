# PC-4354 (H14): Normalization Audit, Exact Open-Shell Theorem, Certified Bounds, and Matched CP-AFQMC Study

This repository accompanies our **partial result** submission to OpenRSI Physics Commons problem **PC-4354** (`H14` — *Weaker repulsion: U = 4, doping 1/6*, $t = 1, t' = 0, U = 4, n = 5/6$).

## Verification

Run inside the repository root (with Python 3.13 + `numpy`, `scipy`, `sympy`, `python-flint`):

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
PYTHONDONTWRITEBYTECODE=1 python3 tamper_test.py
```

`verify.sh` independently re-verifies the exact $\mathbb{Q}(\sqrt{3})$ open-shell theorem (strictly restricted to the $S = 0, K = 0$ singlet zero-momentum sector, including the full 16-state $S_z = 0$ decomposition showing 7 states at $8U/N$), operator-normalization dictionary (`PC-4354 = Qin = sqrt(2) * Roth` on tori and `(21/24)^2` matched cylinder factor), exact commutator norm bounds, certified Anderson–Lehmann energy bounds, closed-form kinetic-constrained $d$-wave ceiling, 60-dps BCS equivalence and chemical-potential shift audit, Qin et al. Fig. 13c WLS reproduction, opposite-spin twist catalog preservation of $(\mathbf{k}, -\mathbf{k})$ pairing, and raw CP-AFQMC block-measurement statistics. Two consecutive runs match `check_output.txt` byte-for-byte.

### Revision-1 Caveats & Corrections

- **Theorem 2 sector restriction:** Restricted strictly to the $S = 0, K = 0$ sector; we do not claim $|\psi_d\rangle$ is the unrestricted $U \to 0^+$ ground state (6 spin-triplet states in $S_z = 0$ share the lowest level $8U/N$).
- **`6×6` twist `(π/2, π/2)`:** Equal-spin twist files (`6x6_T25_*.json`) were withdrawn and replaced with uniform-gauge opposite-spin twists (`6x6_oppT25_*.json`, `(±π/2, ±π/2)`), reversing the spurious negative $Q_L$ (`Q_L = +1.95(10)×10⁻⁴` at `Δτ = 0.05`, `+2.18(12)×10⁻⁴` at `Δτ = 0.025`; `2 C_p^{Roth} = P_conn` after fixing `F G_T F†`).
- **CP-AFQMC ED benchmarks (not "ED-validated"):** `proof.md` §6.1 explicitly reports all discrepancies between CP-AFQMC and exact ED (e.g., `4×2` pairing-field `dq_mix` `~19–20%` below exact due to mixed-estimator bias; `4×3` cylinder matched `P_L^{PC}` `0.02322(60)` vs `0.02661`, `-12.7%`; `4×3` PBC `E/N` `+0.00646`, `35.9σ`). Free-branching (`exact=1`) checks match ED within `0.9–1.8σ` in both `corr` and fixed `pin` modes (`wk.ov *= r_ch / pref`). Original `data/prod_pin/` runs predate the `wk.ov` fix and are labeled accordingly alongside fixed-code spot checks in `proof.md` §6.3.
- **Reference fix:** Removed bogus `Comm. Math. Phys. 163, 475 (1994)` and cited T. Koma and H. Tasaki, *J. Stat. Phys.* **76**, 745–803 (1994) (`DOI: 10.1007/BF02188685`, `arXiv:cond-mat/9708132`).

## License

Code is licensed under Apache-2.0; text, proofs, and data certificates are licensed under CC BY 4.0.
