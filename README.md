# PC-168: Trilinear and Quartic Higgs Self-Couplings at the Electroweak Minimum

This repository contains a reproducible, **partial result** for OpenRSI Physics Commons problem **PC-168** (`PC-000168`: *"Trilinear and quartic Higgs self-couplings at the electroweak minimum"*).

The experimental determination of the Higgs trilinear ($\kappa_3 \equiv \kappa_\lambda = \lambda_3 / \lambda_3^{\mathrm{SM}}$) and quartic ($\kappa_4 = \lambda_4 / \lambda_4^{\mathrm{SM}}$) self-couplings — and whether they agree with the Standard Model (SM) values fixed by $(m_H, G_F)$ — remains **strictly open** and requires new collider data. Rather than claiming an experimental discovery or closing the problem, this package delivers:

1. **Theorem 1** (`scripts/prove_theorem_1.py`, `data/results_t1.json`): Exact SM Higgs potential conventions and 80-dps `python-flint` Arb outward-rounded propagation from PDG 2026 inputs; exact Warsaw/SILH SMEFT dimension-6 ($\delta\kappa_4 = 6\,\delta\kappa_3$, $\kappa_3 = 1 + e_6 + 3 c_{\mathrm{kin}}$, $\kappa_4 = 1 + 6 e_6 + \frac{50}{3} c_{\mathrm{kin}}$, off-shell $h^*(s)\to hh$ shift) and dimension-8 ($\delta\kappa_4 = 8\,\delta\kappa_3$, Jacobian $\det = 4$) mappings; HEFT independence; and exact pure-dim-6 vacuum phase structure ($V(v) = V(0) = 0$ at $\kappa_3 = 3$, $V''(0) = 0$ at $\kappa_3 = 7/3$, barrier $V_b = m_H^2 v^2/54$ at $\phi = v/\sqrt{3}$ for $\kappa_3 = 3$, and $u_{\mathrm{other}} = 1 - 4/(3\delta\kappa_3) \to 1^-$).
2. **Theorem 2** (`scripts/prove_theorem_2.py`, `data/results_t2.json`): Exact Higgs low-energy theorem (LET) amplitudes for $gg\to HH$ and $gg\to HHH$, finite-$m_t$ 1-loop $F_\triangle(s)$ verified against Feynman-parameter $C_0$ to $6.36\times 10^{-45}$ (and heavy-top expansion $\frac{2}{3}[1 + \frac{7}{30}\frac{s}{4m_t^2} + \dots]$), VBF $W_L^+W_L^-\to HH$ cancellation $\kappa_{2V} = \kappa_V^2$ (proving the exact $2\times$ bias when fixing $\kappa_V = 1$ in a composite-Higgs scan), and explicit simultaneous coupling-shift degeneracies in $(\kappa_t, c_{tt}, \kappa_3)$ and $(\kappa_3, \kappa_4)$.
3. **Theorem 3** (`scripts/prove_theorem_3.py`, `data/results_t3.json`): Exact $3\times 3$ coupled Goldstone Equivalence Theorem $J=0$ Lee–Quigg–Thacker matrix ($\max\mathrm{eig} = 6\lambda$, $m_H^{\mathrm{LQT}} = 712.66\,\mathrm{GeV}$ at $|\mathrm{Re}\,a_0|\le 1/2$), asymptotic $hh\to hh$ quartic bound $|\kappa_4| \le 64.874$, exact finite-$s$ peak trilinear bound $|\kappa_3| \le 6.4613$ at $\sqrt{s} = 296.01\,\mathrm{GeV}$ (dim-6 asymmetric window $[-5.249,\,7.342]$), and $O(4)$-singlet $3\to 3$ inelastic breakdown scale $E_{\max}(|\delta\kappa_3|=1) = 12.46\,\mathrm{TeV}$ (matching Chang–Luty `arXiv:1902.05556`).
4. **Theorem 4** (`scripts/prove_theorem_4.py`, `data/results_t4.json`): Exact 1-loop single-Higgs universal wavefunction shift $\delta Z_H = -(\kappa_\lambda^2 - 1)\frac{9 G_F m_H^2}{16\sqrt{2}\pi^2}(\frac{2\pi}{3\sqrt{3}} - 1)$ ($-1.5365\times 10^{-3}$ at $125\,\mathrm{GeV}$, matching DGMP `arXiv:1607.04251` `-1.536e-3`; $-1.5397\times 10^{-3}$ at PDG 2026 $125.13\,\mathrm{GeV}$), scale-independent 1-loop heavy-top Coleman–Weinberg shifts ($-9.456\%$ to $\lambda_3$, $-37.823\%$ to $\lambda_4$), and 1-/2-loop SM $\overline{\mathrm{MS}}$ RGE integration (`Buttazzo et al.` `arXiv:1307.3536` benchmark: $\Lambda_I = 4.765\times 10^9\,\mathrm{GeV}$ at 2-loop).
5. **Theorem 5** (`scripts/prove_theorem_5.py`, `data/results_t5.json`): Exact 80-dps $\chi^2$ quantiles, 13 TeV LO $gg\to HHH$ polynomial analysis (`arXiv:2611.33105v1` Eqs. (2.2)–(2.12)) vs ATLAS/CMS $6b$ bounds and $(\kappa_3, \kappa_4)$ valley shift, HL-LHC Table 2 reconciliation (`arXiv:2504.00672v1`: adopted-best-channel quadrature $7.613\sigma$ vs published $7.6\sigma$), ATLAS fixed-vs-profiled $H+HH$ coupling-shift comparison (`arXiv:2608.07332v1`), and exact unitarity-gap comparison ($|\kappa_3|_{\mathrm{obs}}^{\max} = 6.1 < 6.461$ vs $|\kappa_4|_{\mathrm{obs}}^{\max} = 185 = 2.852\times 64.874$).
6. **Dynamic primary-source audit** (`scripts/audit_literature.py`, `data/audit_report.json`): `14` calculated checks (`9` programmatically flagged, zero hardcoded `verified`/`confirmed` booleans) and `26` manual-reading entries spanning all 4 card sources, PDG 2026 (`1 Jun 2026`), and post-card-date papers through `19 Dec 2026`.
7. **Independent zero-dependency ISO C++17 cross-check** (`scripts/crosscheck.cpp`, `data/results_cpp.json`): Compiled with `g++ -std=c++17 -O2 -Wall -Wextra -Werror` (64-pt Gauss–Legendre, Jacobi $3\times 3$ eigensolver, RK4 2-loop RGEs, $\chi^2$ bisection).

## Quick Verification

```bash
./verify.sh
```

To recompute all theorems, audit, and C++17 outputs from scratch (deterministic, refuses `python3 -O` and `PYTHONOPTIMIZE=1`):

```bash
python3 -B scripts/check_all.py --recompute --skip-manifest
```

`./verify.sh` verifies committed `data/*.json`, recompiles and compares `scripts/crosscheck.cpp` live, checks `26/26` adversarial tamper tests, enforces `PYC_COUNT=0`, and checks every file's SHA-256 against `manifest.json`.

## License

Text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); code in `scripts/` and `verify.sh` is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). See [LICENSE](LICENSE). No third-party PDFs, `.tex` sources, or private data are redistributed.
