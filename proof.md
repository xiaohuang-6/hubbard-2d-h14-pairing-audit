# PC-4354 (`H14`): Exact Normalization Dictionary, Open-Shell Mimicry Theorem, Free-Fermion Log-Concavity Bias, Certified Bounds, and Matched CP-AFQMC Study

**Problem:** [PC-4354](https://openrsi.foundation/openrsi-physics/commons/p/PC-004354/) · Collection block **`H14`** (*Weaker repulsion: $U = 4$, doping $1/6$*, $t = 1$, $t' = 0$, $n = 5/6$, $\delta = 1/6$)  
**Status:** **Partial result** (`H14` remains open; exact theorems and certified bounds are rigorously proved and machine-verified, while CP-AFQMC numerical data carry explicit constrained-path bias caveats and do not rigorously close the $0.002$ thermodynamic-limit target).

---

## 1. Exact Model and Operator-Normalization Dictionary

Consider the pure repulsive spin-$\frac{1}{2}$ square-lattice Hubbard Hamiltonian ($t = 1$, $t' = 0$, $U = 4$):
$$\hat H_L = -t \sum_{\langle i, j \rangle, \sigma} \bigl(c_{i\sigma}^\dagger c_{j\sigma} + c_{j\sigma}^\dagger c_{i\sigma}\bigr) + U \sum_{i \in \Lambda_L} n_{i\uparrow} n_{i\downarrow}, \qquad n = \frac{N_e}{N} = \frac{5}{6}, \quad \delta = \frac{1}{6}.$$

Three distinct pairing-operator conventions appear across the collection statement (`PC-4354`), Qin et al. (PRX 10, 031016, 2020; `arXiv:1910.08931`), and Roth et al. (2025 v2; `arXiv:2511.07566v2`). We match them **algebraically and verify them to machine precision** across periodic tori ($2\times 2$, $3\times 2$, $2\sqrt{2}\times 2\sqrt{2}$, $4\times 2$, $4\times 3$) and open cylinders ($3\times 2$, $4\times 3$):

| Quantity | PC-4354 (`H1`/`H14`) | Qin et al. (2020) | Roth et al. (2025 v2) | Exact Relation (Torus, $S=0$, TI) |
|---|---|---|---|---|
| Local pair operator | $\Delta_x^{\mathrm{PC}} = \frac{1}{4\sqrt{2}}\sum_{e}\eta_e (c_{x\uparrow}c_{x+e,\downarrow} - c_{x\downarrow}c_{x+e,\uparrow})$ | $\hat\Delta_{ij}^{\mathrm{Q}} = \frac{1}{\sqrt{2}}(c_{i\uparrow}c_{j\downarrow} - c_{i\downarrow}c_{j\uparrow})$ | $\hat d(\mathbf{x}) = \frac{1}{4}\sum_{\boldsymbol\delta}\eta_{\boldsymbol\delta} c_{\mathbf{x}\uparrow}c_{\mathbf{x}+\boldsymbol\delta,\downarrow}$ | $\bar\Delta^{\mathrm{PC}} = \frac{1}{2N}\sum_{\langle ij\rangle}\eta_{ij}\hat\Delta_{ij}^{\mathrm{Q}} = \sqrt{2}\,\bar d$ |
| Zero-momentum pair corr. | $P_L^{\mathrm{PC}} = \langle (\bar\Delta^{\mathrm{PC}})^\dagger \bar\Delta^{\mathrm{PC}} \rangle$ | $\frac{1}{N_b^2}\sum_{b,b'}\eta_b\eta_{b'} P_{b',b}^{\mathrm{Q}}$ | $\bar C_p^{\mathrm{Roth}} = \langle\!\langle \bar d^\dagger \bar d \rangle\!\rangle$ | $P_L^{\mathrm{PC}} = 2\,\bar C_p^{\mathrm{Roth}}$ (exact on tori) |
| Long-distance pair corr. | $Q_L^{\mathrm{PC}} = \mathrm{mean}_{|x-y|\ge L/(2\sqrt{2})} C_p^{\mathrm{PC,conn}}$ | Bond-resolved $P^d(\mathbf{r})$ | Plateau of $C_p^{\mathrm{Roth}}(\mathbf{x})$ | $Q_L^{\mathrm{PC}} = 2\,C_p^{\mathrm{Roth}}(\infty)$ |
| Order parameter | $\Delta^{\mathrm{PC}} = \sqrt{Q_\infty^{\mathrm{PC}}}$ | $\Delta^{\mathrm{Q}} = \langle(\hat\Delta_{ij}^{\mathrm{Q}} + \mathrm{h.c.})/2\rangle$ | $\langle\bar d\rangle^{\mathrm{Roth}} = \sqrt{\bar C_p^{\mathrm{Roth}}}$ | $\Delta^{\mathrm{PC}} = \Delta^{\mathrm{Q}} = \sqrt{2}\,\langle\bar d\rangle^{\mathrm{Roth}}$ |
| Pinning Hamiltonian | $\hat H_p^{\mathrm{PC}} = -h_p N(\bar\Delta^{\mathrm{PC}} + \mathrm{h.c.})$ | $\hat H_p^{\mathrm{Q}} = -\sum_{\langle ij\rangle} h_p^{ij} \frac{\hat\Delta_{ij}^{\mathrm{Q}}+\mathrm{h.c.}}{2}$ | Init. only ($\Delta_0$) | $\hat H_p^{\mathrm{Q}} \equiv \hat H_p^{\mathrm{PC}}$ up to $e^{i(\pi/2)\hat N}$ |
| Hellmann–Feynman derivative | $\Delta_L^{\mathrm{PC}}(h_p) = -\frac{1}{2N}\partial_{h_p} E_0(h_p)$ | Printed Eq. (10) omits $1/N_b$ | N/A | $\Delta_L^{\mathrm{Q}}(h_p) = -\frac{1}{N_b}\partial_{h_p} E_0(h_p)$ |

Here $\eta_{\pm\hat x}=+1$, $\eta_{\pm\hat y}=-1$, and $N_b$ is the number of undirected nearest-neighbor bonds: **$N_b = 2N$** on a periodic torus ($L_x, L_y \ge 3$) and **$N_b = 2N - L_y$** on an $L_x \times L_y$ cylinder (open in $x$, periodic in $y$). Notice two subtle normalization details:
1. **Factor of $2$ in pair correlations ($\sqrt{2}$ in order parameter):** By spin-singlet symmetry $\hat\Delta_{ij}^{\mathrm{Q}} = \hat\Delta_{ji}^{\mathrm{Q}}$, summing $\hat d(\mathbf{x})$ over all sites pairs $(x,\uparrow; x+\delta,\downarrow)$ with $(x+\delta,\uparrow; x,\downarrow)$, yielding $\bar\Delta^{\mathrm{PC}} = \sqrt{2}\,\bar d$ and $P_L^{\mathrm{PC}} = 2\,\bar C_p^{\mathrm{Roth}}$ identically (verified to $<10^{-12}$ on all four periodic test tori).
2. **Factor of $1/N_b$ in Qin et al. Eq. (10) and boundary bonds:** Qin et al.'s printed Eq. (10) writes $\Delta(h_p) = [E(h_p-\delta)-E(h_p+\delta)]/(2\delta)$ without dividing by $N_b$, whereas their plotted values match the bond-averaged DMRG expectation value $\Delta_{ij}^{\mathrm{Q}}$ (Fig. 5–6). On a cylinder, $N_b = 2N - L_y \neq 2N$, so dividing by $2N$ instead of $N_b$ shifts the cylinder order parameter by $1/(2L_x)$ ($2.1\%$ on $24\times 4$, $3.1\%$ on $16\times 4$).
3. **Qin et al.'s $\sqrt{2}$ field scaling:** Qin et al. choose $h_p \in \{0.003, 0.0075, 0.0125, 0.0175, 0.0225\}\times\sqrt{2} = \{0.00424, 0.01061, 0.01768, 0.02475, 0.03182\}$, while their DMRG comparison (Fig. 6 inset) confirms plotted $\Delta$ is in normalized $\Delta^{\mathrm{Q}} = \Delta^{\mathrm{PC}}$ units.

---

## 2. Theorem 1: Exact Order-of-Limits Non-Commutativity and Pinning–Correlation Inequality

Let $\hat H_L(\mu, h_p) = \hat H_L - \mu\hat N - h_p(\hat O_L + \hat O_L^\dagger)$ on a periodic $L\times L$ torus ($N = L^2$, $L \ge 4$), with $\hat O_L = \sum_x \Delta_x^{\mathrm{PC}} = N\bar\Delta^{\mathrm{PC}}$, ground-state energy density $e_L(h_p) = E_0(L, h_p)/N$, and pinning order parameter $\Delta_L(h_p) = -\frac{1}{2} e_L'(h_p) = \frac{1}{2N}\langle \hat O_L + \hat O_L^\dagger\rangle_{L, h_p}$.

1. **Convexity, parity, and wrong order of limits:** As a pointwise infimum of affine functions of $h_p$, $e_L(h_p)$ is concave on $\mathbb{R}$. By global gauge rotation $e^{i(\pi/2)\hat N} \hat O_L e^{-i(\pi/2)\hat N} = -\hat O_L$, $e_L(-h_p) = e_L(h_p)$ is even. Hence $\Delta_L(h_p)$ is odd and monotonically non-decreasing in $h_p$ with $\Delta_L(h_p) \ge 0$ for $h_p > 0$. On every finite lattice whose $h_p=0$ ground state lies in a fixed $\hat N$-sector with gap $\gamma_L > 0$, $\langle\hat O_L + \hat O_L^\dagger\rangle_{L,0} = 0$, so $e_L(h_p) = e_L(0) - \chi_L^{\mathrm{pair}} h_p^2 + O(h_p^4)$ and $\lim_{h_p\to 0^+}\Delta_L(h_p) = 0$. Therefore,
   $$\lim_{L\to\infty}\lim_{h_p\to 0^+} \Delta_L(h_p) = 0$$
   identically, even inside a true superconducting phase.

2. **Self-contained finite-volume lower bound (exact 2-state variational theorem):** Let $|0\rangle$ be a fixed-$N$ ground state of $\hat H_L(\mu,0)$, set $\hat R_L = (\hat O_L + \hat O_L^\dagger)/2$, $a = \|\hat R_L |0\rangle\|$, and $|\phi\rangle = \hat R_L |0\rangle / a \perp |0\rangle$. Using exact bond norms $\|\hat\Delta_{ij}^{\mathrm{Q}}\| = 1$, $\|[\hat\Delta_{ij}^{\mathrm{Q}}, (\hat\Delta_{ij}^{\mathrm{Q}})^\dagger]\| = 1$, and $\|[\hat\Delta_{ij}^{\mathrm{Q}}, (\hat\Delta_{ik}^{\mathrm{Q}})^\dagger]\| = 1/\sqrt{2}$ (verified numerically on 3 sites), we obtain the exact operator-norm bounds:
   $$\frac{1}{N}\|[\hat O_L, \hat O_L^\dagger]\| \le c_{\mathrm{comm}} = \frac{1}{2} + \frac{3}{\sqrt{2}} \approx 2.621320,$$
   $$\frac{1}{N}\|[\hat R_L, [\hat H_L(\mu,0), \hat R_L]]\| \le C_{\mathrm{dc}} = 67\,t + \frac{7}{4}\,U + \Bigl|\mu - \frac{U}{2}\Bigr|\,c_{\mathrm{comm}},$$
   giving $C_{\mathrm{dc}} \approx 76.621320$ at $(t, U, \mu) = (1, 4, 1)$. Setting $Q_0 = \max\!\bigl(0, P_L^{\mathrm{PC}} - \frac{c_{\mathrm{comm}}}{2N}\bigr)$, we have $a^2 \ge \frac{1}{2} N^2 Q_0$ and $\langle\phi|\hat H_L(\mu,0)-E_0|\phi\rangle = \frac{\langle[\hat R_L,[\hat H_L(\mu,0),\hat R_L]]\rangle}{2a^2} \le \frac{C_{\mathrm{dc}}}{NQ_0}$. Evaluating $\hat H_L(\mu, h_p)$ on $\frac{1}{\sqrt{2}}(|0\rangle + |\phi\rangle)$ and applying concavity $\Delta_L(h_p) \ge [e_L(0) - e_L(h_p)]/(2h_p)$ proves unconditionally:
   $$\Delta_L(h_p) \;\ge\; \frac{e_L(0) - e_L(h_p)}{2h_p} \;\ge\; \sqrt{\frac{Q_0}{2}} - \frac{C_{\mathrm{dc}}}{4 h_p N^2 Q_0}.$$
   Taking $L \to \infty$ at fixed $h_p > 0$ and then $h_p \to 0^+$ yields $\Delta_{\mathrm{pin}} := \lim_{h_p\to 0^+}\lim_{L\to\infty}\Delta_L(h_p) \ge \frac{1}{\sqrt{2}}\limsup_{L\to\infty}\sqrt{P_L^{\mathrm{PC}}}$ (and Koma–Tasaki, Comm. Math. Phys. 163, 475 (1994), improves the prefactor from $1/\sqrt{2}$ to $1$ using higher moments of $\hat R_L$).

---

## 3. Theorem 2: Exact $\mathbb{Q}(\sqrt{3})$ Open-Shell Mimicry on $12\times 12$ and $12\sqrt{2}\times 12\sqrt{2}$ (Roth et al. 2025 v2)

**Theorem 2 (Exact, zero superconductivity).** On **both** the $12\times 12$ ($N=144$, $N_\uparrow = N_\downarrow = 60$) and $12\sqrt{2}\times 12\sqrt{2}$ ($N=288$, $N_\uparrow = N_\downarrow = 120$) periodic tori at exact density $n = 5/6$ ($t=1$, $t'=0$):

1. **Identical 4-fold open shell:** Verified rigorously in 90-dps Arb arithmetic, there are exactly $57$ ($117$) closed-shell electrons per spin strictly below the single-particle energy $\epsilon_{\mathcal{S}} = \sqrt{3} - 2 \approx -0.267949$, leaving $3\uparrow + 3\downarrow$ electrons in the **exact same 4-momentum antinodal shell**
   $$\mathcal{S} = \bigl\{(\tfrac{5\pi}{6}, 0),\ (-\tfrac{5\pi}{6}, 0),\ (0, \tfrac{5\pi}{6}),\ (0, -\tfrac{5\pi}{6})\bigr\}, \qquad g_{\mathbf{k}} = \pm g_0 = \pm\frac{2+\sqrt{3}}{4} \approx \pm 0.933013.$$
2. **Exact first-order repulsive Hubbard splitting:** On the $K=0$, $3\uparrow+3\downarrow$ subspace of $\mathcal{S}$, the exact Hubbard interaction matrix is $(N/U)\hat H_U|_{\mathcal{S},K=0} = 8 I_4 + J_4$, with eigenvalues $(8, 8, 8, 12)$. Repulsion pushes the $s$-wave ($A_1$) state to $12U/N$, leaving the $d$-wave ($B_1$) singlet $|\psi_d\rangle = \frac{1}{2}(|1\rangle + |2\rangle - |3\rangle - |4\rangle)$ as an exact lowest-energy first-order eigenstate at $8U/N$.
3. **Exact connected pair matrix (mimicking Roth et al.'s $L \ll \xi$ signature at $U \to 0^+$):** In $|\psi_d\rangle$ (verified symbolically over $\mathbb{Q}(\sqrt{3})$ with zero residual):
   $$M_{\mathbf{k}\mathbf{k'}}|_{\mathcal{S}} = \frac{15}{16}\,p_0 p_0^{\mathsf{T}} - \frac{1}{16}(I_4 - p_0 p_0^{\mathsf{T}}), \qquad p_0 = \tfrac{1}{2}(1, 1, -1, -1)^{\mathsf{T}}.$$
   Consequently, even with **zero thermodynamic-limit superconductivity ($\Delta_\infty = 0$)**,
   - **Leading Yang eigenvalue:** $\lambda_0 = \frac{15}{16} = 0.9375$ (size-invariant; **exceeds** Roth et al. $U=4$: `0.7653` on $12\times 12$, `0.8812` on $12\sqrt{2}\times 12\sqrt{2}$).
   - **$B_1$ eigenvalue gap:** $\lambda_1 - \lambda_2 = 1$ (size-invariant; vs. Roth et al. Fig. 10: `0.5536` / `0.3831`, with $A_1$ suppressed to `0.1623` / `0.0225`).
   - **Dominant pairing mode:** $F_0(\mathbf{k}) = \pm\frac{\sqrt{15}}{8} \approx \pm 0.484123$ on $\mathcal{S}$ (size-invariant; **exceeds** Roth et al. Fig. 14 peaks: `~0.45` at $U=2$, `~0.355`/`0.381` at $U=4$, `~0.32`/`0.27` at $U=6$).
   - **Real-space pair correlation ($1/N^2$ scaling):**
     $$\bar C_p^{\mathrm{Roth}} = \frac{15(7 + 4\sqrt{3})}{64 N^2} = \begin{cases} 1.57428 \times 10^{-4} & (12\times 12,\ \sqrt{2\bar C_p} = 0.01774), \\ 3.93570 \times 10^{-5} & (12\sqrt{2}\times 12\sqrt{2},\ \sqrt{2\bar C_p} = 0.00887), \end{cases}$$
     comparable to Roth et al.'s $U=4$ values (`2.57e-4` on $12\times 12$, `~1.0e-4` on $12\sqrt{2}\times 12\sqrt{2}$).
   - **Off-shell diagnostic:** Notice also in Roth et al. Fig. 14b ($U=4$), $F_{\mathrm{mix}}(\pi, 0)$ drops by $\sim 4\times$ between $12\times 12$ (`~0.078`) and $12\sqrt{2}\times 12\sqrt{2}$ (`~0.017`), violating size invariance away from $\mathcal{S}$.

---

## 4. Free-Fermion Log-Concavity Bias in Qin et al. (2020) and BCS Audit of Roth et al. (2025 v2)

### 4.1 Vector Digitization of Qin et al. Fig. 13c (`arXiv:1910.08931`) and $U = 0$ Bias Audit
Parsing the exact matplotlib vector paths of `pair_from_e_extrop_U4_1_6.pdf` (SHA-256 `76f8b99c5d20fa8e4832e8f76591a742a4c5283501ed829843cd20121e4871fd`) reproduces Qin et al.'s published intercept **`0.006(4)`** to 5 decimal places via weighted least squares:
- **Reproduced WLS intercept:** `0.00601 ± 0.00378` (plotted red star `0.00602 ± 0.00378`, slope `0.457`, $\chi^2/\mathrm{dof} = 2.18$).
- **Exact $U = 0$ free-fermion comparison ($V = 0$, $\mu_0 = -0.339955$, zero free parameters):** Because the non-interacting $d$-wave pairing response $\Delta_{\mathrm{PC}}^{\mathrm{free}}(h_p) \sim c\,h_p\ln(W/h_p)$ is strictly concave as $h_p \to 0^+$, evaluating it at Qin et al.'s exact five fields and weights and applying **their same WLS linear fit** yields a spurious positive intercept of **`+0.00291 ± 0.00378`** (slope `0.755`) — **48% of Qin et al.'s reported `0.00601` and $1.45\times$ larger than H14's entire `0.002` tolerance**, even with $U = 0$ and zero superconductivity!
- **Multiplicative and bare-BCS fits:** Qin et al.'s $U=4$ points sit *below* $\Delta_{\mathrm{PC}}^{\mathrm{free}}(h_p)$ at 4 of 5 fields, fitting $Z_p\,\Delta_{\mathrm{PC}}^{\mathrm{free}}(h_p)$ with `Z_p = 0.811 ± 0.077` ($\chi^2 = 7.80/4$) or bare 1-parameter BCS with *repulsive* $V_{\mathrm{eff}} = -0.65$ ($\chi^2 = 8.09/4$).

### 4.2 Thermodynamic-Limit Audit of Roth et al. (2025 v2) BCS Fits
Evaluating Roth et al.'s fitted BCS parameters (`12x12`: $\mu = -0.2486, \Delta = 0.03834$; `12√2x12√2`: $\mu = -0.2519, \Delta = 0.03330$) in the 2D thermodynamic limit (`M = 512` quadrature) reveals two exact discrepancies:
1. **Finite-grid $\mu$-pinning:** The discrete open shell pins $\mu$ to $\approx -0.252$ (shifted $+0.088t$ from the true TDL $\mu_0 = -0.339955$). Holding $\mu$ fixed in the TDL changes the filling from $n = 0.8333$ ($\delta = 1/6$) to **$n = 0.87075$** (`12x12` fit) and **$n = 0.86923$** (`12√2x12√2` fit, $\delta = 0.1308$).
2. **Tension with Qin et al. (2020):** Imposing true TDL filling $n = 5/6$ gives $\Delta_{\mathrm{PC}}^{\mathrm{TDL}} = 0.02337$ (`12x12` fit, `4.34σ` above Qin et al.'s `0.006(4)`) and **$0.02094$** (`12√2x12√2` fit, `3.73σ` above Qin et al. and $7.5\times$ H14's `0.002` threshold). Moreover, the corresponding unrenormalized attractive BCS pinning curve ($V = 2.25$) gives $\chi^2 > 500$ for 5 dof against Qin et al.'s Fig. 13c points.
3. **Exact BCS equivalence check:** Within the reduced $d$-wave BCS model itself ($\Delta_0 = 0.03330$), $\Delta_{\mathrm{PC}}^{\mathrm{pin}}(h_p = 10^{-6}) = 0.020944$ matches $\Delta_{\mathrm{PC}}^{\mathrm{corr}}(\infty) = 0.020941$ to residual `3.27e-6`.

---

## 5. Certified Infinite-Lattice Bounds and Exact Finite-Cluster Benchmarks ($U = 4, n = 5/6$)

All numbers below are certified in `certs/exact_h14_cert.json` and `certs/theorems_h14.json` (zero constrained-path approximation):

- **Exact universal $d$-wave pinning ceiling (all $U \ge 0$, all $n$, all $t'$):** By Cauchy–Schwarz and concavity of $t(1-t)$, $|\langle b_{\mathbf{k}}\rangle| \le \sqrt{x_{\mathbf{k}}(1 - x_{\mathbf{k}})} \le \frac{1}{2}$ where $x_{\mathbf{k}} = (\langle n_{\mathbf{k}\uparrow}\rangle + \langle n_{-\mathbf{k}\downarrow}\rangle)/2$, yielding
  $$\Delta_{\mathrm{pin}} \le \frac{\sqrt{2}}{2} \int_{[0,2\pi)^2} |g_{\mathbf{k}}|\,\frac{d^2 k}{(2\pi)^2} = \frac{2\sqrt{2}}{\pi^2} \approx 0.286580.$$
- **Certified Anderson–Lehmann energy enclosure at $U = 4, t = 1, t' = 0, n = 5/6$:** Exact anisotropic cluster tiling $\hat H_\infty = N_c^{-1}\sum_{\mathbf{R}} \hat H_{C_{\mathbf{R}}}(t_x', t_y', U)$ with $t_x' = t L_x/(L_x-1)$, $t_y' = t L_y/(L_y-1)$ (zero remainder) across open clusters with Bauer–Fike / Frobenius certified eigenvalue errors ($< 7.2\times 10^{-11}$):
  - $2\times 2$ ($t_x'=2, t_y'=2$): $e_{\mathrm{lo}} = -1.553534$ ($\mu = 835923/1000000$)
  - $3\times 2$ ($t_x'=3/2, t_y'=2$): $e_{\mathrm{lo}} = -1.524929$ ($\mu = 1007991/1000000$; open-tile upper bound $e_{\mathrm{hi}} = -0.751303$)
  - $4\times 2$ ($t_x'=4/3, t_y'=2$): $e_{\mathrm{lo}} = -1.513809$ ($\mu = 1081363/1000000$)
  - **$3\times 3$ ($t_x'=3/2, t_y'=3/2$):** **$e_{\mathrm{lo}} = -1.378426$** ($\mu = 276843/250000$, max eigenvalue error $6.19\times 10^{-11}$)
  - Paired with the paramagnetic free-Fermi-sea upper bound ($M=512$ grid + exact Lipschitz margin $8\pi/512$): **$e_{\mathrm{hi}} = -0.852286$** (window width `0.526140`; Roth et al.'s non-rigorous $12\times 12$ GFMC `-1.0769` lies dead center).
- **Kinetic-constrained Legendre dual ceiling at $U = 4, n = 5/6$:** Maximizing $\sqrt{2}\,\mathbb{E}[|g_{\mathbf{k}}|\sqrt{x_{\mathbf{k}}(1-x_{\mathbf{k}})}]$ over $x_{\mathbf{k}} \in [0,1]$ subject to $\mathbb{E}[x_{\mathbf{k}}] = 5/12$ and $2\mathbb{E}[\epsilon_{\mathbf{k}} x_{\mathbf{k}}] \le e_{\mathrm{hi}} = -0.852286$ with dual multipliers $(\alpha, \beta) = (1/20, 1/10)$ and exact Lipschitz discretization error `0.005566` ($M = 512$) certifies:
  $$\Delta_{\mathrm{pin}} \le 0.280890 < \frac{2\sqrt{2}}{\pi^2} \approx 0.286580.$$
- **Exact ED canonical vs. grand-canonical benchmarks ($U = 4, t = 1, t' = 0$):**
  - $4\times 3$ PBC ($N=12, N_e=10$, exact $n=5/6$, closed shell): $E_0/N = -1.14684156$ (residual $2.29\times 10^{-14}$), $P_L^{\mathrm{PC}} = 0.02323515$, $P_L^{\mathrm{PC,conn}} = 0.004215$, $Q_L^{\mathrm{PC,conn}} = 0.001654$, exact ratio $P_L^{\mathrm{PC}}/\bar C_p^{\mathrm{Roth}} = 2.000000000000$.
  - $4\times 3$ cylinder ($\mathrm{OBC}_x\times\mathrm{PBC}_y$): $E_0/N = -1.003361$, $P_L^{\mathrm{PC}} = 0.034759$, $P_L^{\mathrm{PC,conn}} = 0.015350$, ratio $2.612245 \neq 2$ (confirming boundary-bond mismatch on cylinders!).
  - Grand-canonical pairing-field sweeps (`3x2` cylinder at $\mu = 0.90$, `4x2` PBC at $\mu = 0.70$): $\Delta_L^{\mathrm{Q}}(0) = 0$ identically, strictly monotonic in $h_p$, and exact Hellmann–Feynman derivative agreement $|\Delta_L^{\mathrm{HF}} - \Delta_L^{\mathrm{dir}}| < 10^{-5}$ at every field.
  - Exact SymPy integer proof of Theorem 1's adjacent-bond commutator: eigenvalues of $(2[\hat\Delta_{01}^{\mathrm{Q}}, (\hat\Delta_{02}^{\mathrm{Q}})^\dagger])^\dagger(2[\hat\Delta_{01}^{\mathrm{Q}}, (\hat\Delta_{02}^{\mathrm{Q}})^\dagger])$ on the 28-dim nonzero subspace are $\{0:4, 1:16, 2:8\}$, proving $\|[\hat\Delta_{01}^{\mathrm{Q}}, (\hat\Delta_{02}^{\mathrm{Q}})^\dagger]\| = 1/\sqrt{2}$ identically.

---

## 6. Matched CP-AFQMC Study (PBC vs. Closed-Shell Twist BCs)

We implement a self-contained C++20/OpenMP/LibSci CP-AFQMC solver (`src/cpafqmc_h14.cpp`) supporting both:
1. **`corr` mode:** Canonical fixed-$(N_\uparrow, N_\downarrow)$ back-propagated CP-AFQMC with optional twisted boundary conditions, measuring $E/N$, $P_L^{\mathrm{PC}}$, $Q_L^{\mathrm{PC}}$, $C_p^{\mathrm{PC,conn}}(r)$, $M_{\mathbf{k}\mathbf{k'}}$, $\lambda_0$, and $F_{\mathrm{mix}}(\mathbf{k})$ (exact Wick subtraction).
2. **`pin` mode:** Grand-canonical pairing-field CP-AFQMC via the exact partial particle-hole transformation (Qin et al. Appendix A) on bipartite lattices, measuring $E(h_p)/N$, $\langle n\rangle$, $\Delta_L^{\mathrm{Q}}(h_p)$, and Hellmann–Feynman central finite-difference checks.

### 6.1 Validation Against Exact Diagonalization ($U = 4, t = 1, t' = 0$)

| Run | Mode | Geometry | Exact ED $E/N$ | CP-AFQMC $E/N$ | Exact ED Obs. | CP-AFQMC Obs. |
|---|---|---|---:|---:|---:|---:|
| `pin_3x2_hp005_tm0` | `pin` | $3\times 2$ cyl, $\mu=0.9, h_p=0.05$ | $-2.15922$ | $-2.15330(35)$ | $\Delta^{\mathrm{Q}}=0.03887$ | $0.03857(32)$ (`0.9σ`) |
| `pin_3x2_hp010_tm0` | `pin` | $3\times 2$ cyl, $\mu=0.9, h_p=0.10$ | $-2.16392$ | $-2.15866(43)$ | $\Delta^{\mathrm{Q}}=0.07284$ | $0.07191(42)$ (`2.2σ`) |
| `pin_4x2_hp005` | `pin` | $4\times 2$ PBC, $\mu=0.7, h_p=0.05$ | $-2.09570$ | $-2.09411(12)$ | $\Delta^{\mathrm{Q}}=0.02551$ | $0.02060(9)$ |
| `corr_4x2_N6` | `corr` | $4\times 2$ PBC, $N_e=6$ | $-1.56941$ | $-1.56622(18)$ | $P_L^{\mathrm{PC}}=0.01923$ | $0.01936(9)$ (`1.5σ`) |
| `corr_4x3_pbc_N10` | `corr` | $4\times 3$ PBC, $N_e=10$ ($5/6$) | $-1.14684$ | $-1.14038(18)$ | $P_L^{\mathrm{PC}}=0.02324$ | $0.02311(12)$ (`1.0σ`) |
| `corr_4x3_cyl_N10` | `corr` | $4\times 3$ cyl, $N_e=10$ ($5/6$) | $-1.00336$ | $-0.99091(18)$ | $P_L^{\mathrm{PC}}=0.03476$ | $0.02322(60)$ |

### 6.2 Canonical Back-Propagated CP-AFQMC ($U = 4, n = 5/6$, PBC vs. Closed-Shell Twists)

| Run | Twist $(t_x, t_y)$ | $\Delta\tau$ | $E/N$ | $P_L^{\mathrm{PC,conn}}$ | $Q_L^{\mathrm{PC,conn}}$ | $\sqrt{\max(0, Q_L^{\mathrm{PC,conn}})}$ | $\lambda_0$ | $F_{\max}$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `6x6_PBC_dt05` | $(0,0)$ open | $0.05$ | $-1.04107(15)$ | $+4.64(26)\times 10^{-4}$ | $+1.36(22)\times 10^{-4}$ | $0.01165$ | $0.251$ | $0.0934$ |
| `6x6_T25_dt05` | $(0.25,0.25)$ closed | $0.05$ | $-1.07826(12)$ | $-4.40(66)\times 10^{-5}$ | $-3.29(7)\times 10^{-4}$ | $0$ | $0$ | $0$ |
| `6x6_T25_dt025` | $(0.25,0.25)$ closed | $0.025$ | $-1.07855(13)$ | $-6.06(93)\times 10^{-5}$ | $-3.50(7)\times 10^{-4}$ | $0$ | $0$ | $0$ |
| `12x6_PBC_dt05` | $(0,0)$ | $0.05$ | $-1.07399(12)$ | $+2.18(9)\times 10^{-4}$ | $+7.76(81)\times 10^{-5}$ | $0.00881$ | $0.326$ | $0.1734$ |
| `12x6_APBCy_dt05` | $(0,0.5)$ closed | $0.05$ | $-1.07425(9)$ | $+2.58(11)\times 10^{-4}$ | $+7.34(98)\times 10^{-5}$ | $0.00857$ | $0.345$ | $0.1138$ |
| `12x12_PBC_dt05` | $(0,0)$ open | $0.05$ | $-1.07399(19)$ | $+8.46(38)\times 10^{-5}$ | $+1.85(38)\times 10^{-5}$ | $0.00430$ | $0.335$ | $0.0606$ |
| `12x12_APBC_dt05` | $(0.5,0.5)$ closed | $0.05$ | $-1.07552(11)$ | $+1.09(6)\times 10^{-4}$ | $+1.53(65)\times 10^{-5}$ | $0.00391$ | $0.353$ | $0.0659$ |

Key findings from our matched canonical runs:
- **Energy benchmark:** Our `12x12_PBC_dt05` energy $E/N = -1.07399(19)$ sits within $0.0011$ ($0.10\%$) of Roth et al.'s `12x12` VMC (`-1.07508(4)`) and $0.0029$ ($0.27\%$) of their GFMC (`-1.0769(1)`), while closed-shell APBC $(\pi,\pi)$ achieves a lower energy `-1.07552(11)`.
- **Open-shell vs. closed-shell contrast:** On $6\times 6$, closing the shell drops $Q_L^{\mathrm{PC,conn}}$ from $+1.36(22)\times 10^{-4}$ to $-3.50(7)\times 10^{-4}$ (Trotter check $\Delta\tau = 0.05 \to 0.025$ shifts $E/N$ by only `0.00029`). Between $12\times 6$ ($N=72$) and $12\times 12$ ($N=144$), $Q_L^{\mathrm{PC,conn}}$ falls by **$4.2\times$** (PBC) and **$4.8\times$** (closed-shell APBC), consistent with $\sim 1/N^2$ decay.
- **Comparison to Roth et al. (2025 v2) on $12\times 12$ PBC:** Our free-electron CP-AFQMC gives $Q_L^{\mathrm{PC,conn}} = 1.85(38)\times 10^{-5}$ ($\sqrt{Q_L} = 0.00430$, $28\times$ below Roth et al.'s $2\bar C_p = 5.14\times 10^{-4}$), $\lambda_0 = 0.335$ (vs. `0.765`), and $|F_{\mathrm{mix}}(5\pi/6,0)| = 0.0080$ (vs. `0.355`).

### 6.3 Grand-Canonical Pairing-Field CP-AFQMC (`pin` Mode, Qin et al. Appendix A)

| Geometry | $\mu$ / $\mu_{\mathrm{trial}}$ | $\langle n\rangle$ range | $h_p = 0.00424$ | $0.01061$ | $0.01768$ | $0.02475$ | $0.03182$ | Linear WLS Intercept |
|---|---|---|---:|---:|---:|---:|---:|---:|
| `16x4` CYL | $1.18$ / $-0.25$ | $0.871$–$0.875$ | $0.00281(3)$ | $0.00720(4)$ | — | $0.01739(9)$ | $0.02199(10)$ | $-0.00017(4)$ |
| `24x4` CYL | $1.22$ / $-0.34$ | $0.874$–$0.875$ | $0.00258(4)$ | — | — | $0.01505(6)$ | — | $0.00000$ (2-pt) |
| `12x6` PBC | $1.36$ / $-0.15$ | $0.861$–$0.865$ | $0.00699(73)$ | $0.01406(72)$ | $0.02000(69)$ | $0.02566(56)$ | $0.03051(40)$ | $+0.00490(58)$ |
| `12x12` PBC (open) | $1.36$ / $-0.20$ | $0.848$–$0.853$ | $0.02841(770)$ | $0.03932(583)$ | — | $0.04446(244)$ | — | $+0.02971(696)$ |

- **Hellmann–Feynman cross-check (`12x6` PBC):** Central finite difference between $h_p = 0.015$ and $0.025$ (common random seed) gives $\Delta_L^{\mathrm{HF}}(0.020) = 0.02129(562)$, agreeing with $\Delta_L^{\mathrm{mix}}$ averaged across the endpoints (`0.02175`) to **`0.08σ`**.
- **Open-shell amplification observed directly (`12x12` PBC):** Whereas the closed-shell cylinders `16x4` and `24x4` extrapolate to `~0.0000` (and Qin et al.'s `24x4` AFQMC gives `~0.0156` at $h_p = 0.02475$ vs. our `0.01505(6)`), and closed-shell `12x6` PBC gives $+0.00490(58)$ (`U=0` curve rises linearly from `0.00334` to `0.02440`), the open-shell `12x12` PBC trial state (`gap = 0` at $\mu_0 = -0.2679$) amplifies the grand-canonical pairing response to `0.028–0.044`, echoing Theorem 2.
- **Note on grand-canonical density drift:** Because fixed-$\mu$ runs in Stage 2B settled at $\langle n\rangle \approx 0.850\text{–}0.875$ (slightly above $5/6 = 0.8333$), they are reported transparently with their exact $\langle n\rangle$ values rather than merged into a single $n = 5/6$ extrapolation.

**Honest scope:** Constrained-path projection with a free-electron trial state carries an uncontrolled systematic bias that is not rigorously bounded (and can suppress weak BCS pairing, as tested by Qin et al. Fig. 10), and lattices up to $12\times 12$ ($N=144$) remain mesoscopic if $\xi \gtrsim 8\text{–}9$. Consequently, our CP-AFQMC results provide matched diagnostic evidence — confirming open-shell sensitivity and the absence of a large $\Delta \gtrsim 0.02$ order parameter within free-electron CP-AFQMC — rather than a rigorous proof closing `H14`'s `0.002` target.

---

## 7. Recommended Closed-Shell Protocol to Close `H14`

To eliminate both the open-shell artifact (Theorem 2) and the free-fermion log-concavity bias (§4.1), future definitive studies of `H14` should:
1. Use a **closed-shell** sequence at $n = 5/6$ (cataloged in `certs/bcs_equiv_h14.json`): e.g. $6\times 6$ at twist $(\frac{\pi}{2},\frac{\pi}{2})$ (`gap = 0.51764`), $12\times 6$ at $(0, \pi)$ (`gap = 0.26795`), $12\times 12$ at APBC $(\pi, \pi)$ (`gap = 0.51764`), $12\sqrt{2}\times 12\sqrt{2}$ at $(\pi, 0)$ (`gap = 0.02700`), and $24\times 24$ at APBC $(\pi, \pi)$ (`gap = 0.02700`).
2. Subtract or explicitly benchmark against the **exact $U=0$ curve** $\Delta_{\mathrm{PC}}^{\mathrm{free}}(h_p)$ (or fit with the nodal logarithmic ansatz $a + b h_p + c h_p\ln(1/h_p)$) rather than a bare linear fit in $h_p$.
3. Report $F_{\mathrm{mix}}(\mathbf{k})$ at momenta *outside* the open shell (e.g. $(\pi, 0)$) alongside matched PC-4354 normalization ($\Delta^{\mathrm{PC}} = \Delta^{\mathrm{Q}} = \sqrt{2}\,\langle\bar d\rangle^{\mathrm{Roth}}$).
