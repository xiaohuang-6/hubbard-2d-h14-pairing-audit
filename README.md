# PC-4354 (H14): Normalization Audit, Exact Open-Shell Theorem, Certified Bounds, and Matched CP-AFQMC Study

This repository accompanies our **partial result** submission to OpenRSI Physics Commons problem **PC-4354** (`H14` — *Weaker repulsion: U = 4, doping 1/6*, $t = 1, t' = 0, U = 4, n = 5/6$).

## Verification

Run inside the repository root (with Python 3.13 + `numpy`, `scipy`, `sympy`, `python-flint`):

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
PYTHONDONTWRITEBYTECODE=1 python3 tamper_test.py
```

`verify.sh` independently re-verifies the exact $\mathbb{Q}(\sqrt{3})$ open-shell theorem, operator-normalization dictionary (`PC-4354 = Qin = sqrt(2) * Roth` on tori), exact commutator norm bounds, certified Anderson–Lehmann energy bounds, closed-form kinetic-constrained $d$-wave ceiling, 60-dps BCS equivalence and chemical-potential shift audit, Qin et al. Fig. 13c WLS reproduction, and raw CP-AFQMC block-measurement statistics. Two consecutive runs match `check_output.txt` byte-for-byte.

## License

Code is licensed under Apache-2.0; text, proofs, and data certificates are licensed under CC BY 4.0.
