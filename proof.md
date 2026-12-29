# PC-168: Certified Analytical, Numerical, and Primary-Source Partial Result on the Trilinear and Quartic Higgs Self-Couplings

## Scope, Honest Status, and What Is New Relative to Published Work

Problem **PC-168** (`PC-000168`) asks for the trilinear ($\lambda_3$, modifier $\kappa_3 \equiv \kappa_\lambda$) and quartic ($\lambda_4$, modifier $\kappa_4$) Higgs self-couplings at the electroweak minimum and whether they agree with the Standard Model (SM) predictions fixed by $(m_H, v)$. That question remains **strictly open** experimentally: as of December 2026, direct di-Higgs ($HH$) searches at the LHC have not yet observed SM $HH$ production ($\mu_{HH} = 0.8^{+0.9}_{-0.7}$, $1.1\sigma$ observed / $1.3\sigma$ expected in `arXiv:2602.23991v3`, *Phys. Rev. Lett.* 137, 131803 (2026)), and triple-Higgs ($HHH$) production remains over two orders of magnitude above the SM rate ($\mu_{HHH} < 588$ observed / $572$ expected in `arXiv:2607.05145v3`).

To separate known benchmarks from genuine advances, we explicitly distinguish:

- **Published benchmarks reproduced and certified** (with PDG 2026 80-dps `python-flint` Arb balls): SM couplings (PDG 2026 Eq. (11.8)), the 1D finite-$s$ and asymptotic $hh\to hh$ unitarity slices $|\kappa_3| \le 6.4613$ (at $\kappa_4=1$) and $|\kappa_4| \le 64.874$ (`arXiv:1704.02311` Eq. (29): `6.5` and `65`), the pure-Goldstone 10-state $3G\to 3G$ cutoff `13.32 TeV` (`13.31 TeV` at $125/246\,\mathrm{GeV}$; `arXiv:1902.05556v2` Eq. (2.20): `13.4 TeV`), the single-species $Z_L^4\to Z_L^4$ cutoff `6.072 TeV` (`arXiv:1902.05556v2` Table 1: `6.1 TeV`), the DGMP universal Higgs wavefunction shift $\delta Z_H = -1.5365\times 10^{-3}$ at $125\,\mathrm{GeV}$ (`arXiv:1607.04251v3`: `-1.536e-3`), and the 2-loop SM $\overline{\mathrm{MS}}$ RGE benchmark (`arXiv:1307.3536`).
- **New analytical, numerical, and audit results established here:**
  1. **Exact 2D finite-$s$ $hh\to hh$ unitarity region $\mathcal{U}_2$ (refuting the post-Eq. (29) independence claim of `arXiv:1704.02311`):** `arXiv:1704.02311` asserts that $|\kappa_3| \le 6.5$ and $|\kappa_4| \le 65$ hold independently even when both vary simultaneously because $h^3$ and $h^4$ *"cannot cancel each other over the whole range of $\sqrt{s}$."* We prove the exact necessary-and-sufficient envelope $|\kappa_3| \le \kappa_3^{\max}(\kappa_4) = \inf_{x>4}\sqrt{(\kappa_4^{\max} + \kappa_4\beta(x))/(3\beta(x)h(x))}$ for $|\kappa_4| \le \kappa_4^{\max} = 64.874$, showing that $\kappa_3^{\max}(\kappa_4)$ increases strictly from **`0`** (exact $x\to\infty$ limit at $\kappa_4 = -64.874$) through `5.5055` ($\kappa_4 = -30$) and `6.4613` ($\kappa_4 = 1$) to **`7.8470`** at $\kappa_4 = +64.874$ (**`+21.45%`** wider than Eq. (29)), while Eq. (29) corners $(6.4613, -30)$ and $(6.4613, -60)$ **violate** $|\mathrm{Re}\,a_0|\le 1/2$ (`max |a_0| = 0.635` and `0.782`). Area ratio $\mathrm{Area}(\mathcal{U}_2)/\mathrm{Area}(\text{Eq. (29) rect}) = 0.9588$. Along the exact all-orders dim-6 line $\kappa_4 = 6\kappa_3 - 5$ (replacing DLGS Eqs. (30)–(31)'s separate linearized checks), the allowed window is strongly asymmetric: **`[-5.2486, 7.3424]`**.
  2. **Complete 20-state $O(4)$ $3\to 3$ and $10\times 35$ $2\to 4$ inelastic unitarity matrices of $V_6$ (tightening `arXiv:1902.05556v2` Eq. (2.20)):** Including the physical Higgs $h$ alongside the 3 Goldstone modes completes the $O(4)$ multiplet and raises the $3\to 3$ eigenvalue from `21/2` (mult. 3, `13.32 TeV`) to **`12`** (mult. 4, spectrum `{12: 4, 3: 16}`), tightening the model-independent breakdown scale by exact factor $\sqrt{7/8} = 0.93541$ (`-6.46%`) to **`12.461 ± 0.011 TeV / |\delta\kappa_3|^{1/2}`**. Exact parity-block SVD of the full $10\times 35$ $2\to 4$ matrix gives $\max\sigma^2 = 216$ and **`14.818 ± 0.013 TeV / |\delta\kappa_3|^{1/2}`**, proving $3\to 3$ strictly dominates $2\to 4$ for $V_6$.
  3. **Exact all-orders SMEFT $(V_6 + V_8)$ breakdown scale for independent $(\delta\kappa_3, \delta\kappa_4)$ (tightening `arXiv:1902.05556v2` Table 1 and bounding CMS `HHH -> 6b`):** Eliminating bare $\lambda$ in favor of physical $(v, m_H^2)$ yields the pole-free exact all-orders parameterization $\tilde{e}_6 = 4\delta\kappa_3 - \frac{1}{2}\delta\kappa_4$ and $\tilde{e}_8 = \frac{1}{4}\delta\kappa_4 - \frac{3}{2}\delta\kappa_3$. Complete 35-state $O(4)$ $4\to 4$ diagonalization of $V_8$ yields exact spectrum `{120: 1, 60: 9, 12: 25}`, tightening Chang & Luty's $Z_L^4\to Z_L^4$ (`105/2`, `6.072 TeV`) by $(7/16)^{1/4} = 0.8133$ (`-18.67%`) to **`4.938 TeV / |\delta\kappa_3 - \delta\kappa_4/6|^{1/4}`**. Retaining the $O(v^2)$ 6-point piece of $V_8$ inside the full 20-state $3\to 3$ matrix (where pure-Goldstone $\pi^6$ vanishes identically at $\delta\kappa_3 = 0$) yields **`3.532 TeV`** at $(\delta\kappa_3, \delta\kappa_4) = (1, 0)$, **`615.7 GeV`** ($4\to 4$: `2.098 TeV`) at CMS Run 2 `HHH -> 6b` $(\kappa_3=1, \kappa_4=185)$, and **`843.6 GeV`** ($4\to 4$: `2.456 TeV`) at HL-LHC S3 $(\kappa_3=1, \kappa_4=99)$ — assuming no dim-10+ cancellations.
  4. **Quantitative primary-source audits (`14` calculated checks, `9` flagged):** Reconciles HL-LHC Table 2 (`arXiv:2504.00672v1`: adopted-best-channel quadrature **`7.613 sigma`** vs published `7.6 sigma`), quantifies the `arXiv:2611.33105v1` $gg\to HHH$ $(\kappa_3,\kappa_4)$ valley shift across the Run 2 HH interval, and flags `CMS HIG-24-012` (`arXiv:2607.05145v3`) citing `ATLAS 2411.02040` as `139 fb^-1` vs actual `126 fb^-1` (`AUD-14`), plus 8 additional updates/discrepancies through December 2026.

All interval bounds propagate experimental uncertainties via 80-dps `python-flint` Arb balls, and no digitized contour points are invented.

---

## Theorem 1 — SM Potential, Conventions, SMEFT/HEFT Mapping, and Dim-6 Vacuum Structure

*Script:* `scripts/prove_theorem_1.py` · *Data:* `data/results_t1.json`

### 1.1 Exact SM Potential and PDG 2026 Values

Writing the SM doublet in unitary gauge as $\Phi = \frac{1}{\sqrt{2}}(0,\,v+h)^\top$ with $V(\Phi) = -\mu^2(\Phi^\dagger\Phi) + \lambda(\Phi^\dagger\Phi)^2$, exact minimization $V'(v) = 0$ yields $\mu^2 = \lambda v^2$, $m_H^2 = 2\lambda v^2$, and
$$
V_{\mathrm{SM}}(h) = -\frac{m_H^2 v^2}{8} + \frac{1}{2} m_H^2 h^2 + \frac{m_H^2}{2v} h^3 + \frac{m_H^2}{8v^2} h^4.
$$
- **Lagrangian convention** ($\mathcal{L} \supset -\lambda_3 h^3 - \lambda_4 h^4$): $\lambda_3^{\mathrm{SM}} = m_H^2/(2v) = \lambda v$, $\lambda_4^{\mathrm{SM}} = m_H^2/(8v^2) = \lambda/4$, with $\lambda_3^{\mathrm{SM}}/v = \lambda$.
- **Feynman-rule convention** (PDG 2026 Eq. (11.8)): $-i\,3!\,\lambda_3 = -i\,3m_H^2/v$ and $-i\,4!\,\lambda_4 = -i\,3m_H^2/v^2 = -i\,6\lambda$.

Propagating PDG 2026 inputs — $m_H = 125.13 \pm 0.11\,\mathrm{GeV}$ (Sec. 10.4.2 Eq. (10.34)) and $G_F/(\hbar c)^3 = 1.1663785(6)\times 10^{-5}\,\mathrm{GeV}^{-2}$ (Physical Constants table; updated final digit relative to earlier $7(6)$) — with 80-dps outward-rounded Arb balls gives:

| Quantity | Arb 80-dps midpoint | Arb radius | Outward enclosure |
| --- | --- | --- | --- |
| $v = (\sqrt{2} G_F)^{-1/2}$ [GeV] | `246.21967190389` | `6.33312e-5` | `[246.21960857269, 246.21973523510]` |
| $\lambda_{\mathrm{SM}} = m_H^2/(2v^2)$ | `0.12913602008484` | `0.000227210` | `[0.12890881020576, 0.12936322996393]` |
| $\lambda_3^{\mathrm{SM}} = m_H^2/(2v)$ [GeV] | `31.795828476548` | `0.0559353` | `[31.739893138409, 31.851763814688]` |
| $\lambda_4^{\mathrm{SM}} = m_H^2/(8v^2)$ | `0.032284005021211` | `5.68025e-5` | `[0.032227202551439, 0.032340807490982]` |
| $3m_H^2/v$ [GeV] | `190.77497085929` | `0.335612` | `[190.43935882999, 191.11058288859]` |
| $3m_H^2/v^2$ | `0.77481612050906` | `0.00136326` | `[0.77345286123273, 0.77617937978539]` |
| $V_{\mathrm{SM}}(0)$ [$\mathrm{GeV}^4$] | `-1.1865291130337e8` | `2.08765e5` | `[-1.1886167631265e8, -1.1844414629410e8]` |

### 1.2 SMEFT Dimension-6, Dimension-8, Kinetic Operator, and HEFT

Extending the potential by $\Delta V = \frac{e_6\lambda}{v^2}(\Phi^\dagger\Phi)^3 + \frac{e_8\lambda}{v^4}(\Phi^\dagger\Phi)^4$ ($e_6 = -2 C_H v^4/(m_H^2 \Lambda^2)$ in Warsaw basis; $e_6 = +c_6$ in SILH) and eliminating $(\mu^2, \lambda)$ at fixed physical $(v, m_H^2)$ yields:
- **Pure dimension-6 ($e_8 = 0$):** $\kappa_3 = \frac{5e_6 + 2}{3e_6 + 2}$, $\kappa_4 = \frac{15e_6 + 2}{3e_6 + 2}$, so $\delta\kappa_4 = 6\,\delta\kappa_3$ **identically to all orders in $e_6$** ($c_5 = \frac{3m_H^2}{8v^3}\delta\kappa_3$, $c_6 = \frac{m_H^2}{16v^4}\delta\kappa_3$).
- **Pure dimension-8 ($e_6 = 0$):** $\kappa_3 = \frac{7e_8 + 2}{3e_8 + 2}$, $\kappa_4 = \frac{35e_8 + 2}{3e_8 + 2}$, so $\delta\kappa_4 = 8\,\delta\kappa_3$ **identically to all orders in $e_8$** (Jacobian $\det = 4$). In general, $\tilde{e}_6 \equiv \frac{e_6}{1+\frac{3}{2}(e_6+e_8)} = 4\delta\kappa_3 - \frac{1}{2}\delta\kappa_4$ and $\tilde{e}_8 \equiv \frac{e_8}{1+\frac{3}{2}(e_6+e_8)} = \frac{1}{4}\delta\kappa_4 - \frac{3}{2}\delta\kappa_3$ hold **to all orders without poles**.
- **Kinetic operator** $c_{\mathrm{kin}} = (C_{H\square} - \frac{1}{4}C_{HD})v^2/\Lambda^2$ at $C_{HD} = 0$: $\kappa_3^{\text{on-shell}} = 1 + e_6 + 3 c_{\mathrm{kin}}$, $\kappa_4^{\mathrm{canon}} = 1 + 6 e_6 + \frac{50}{3} c_{\mathrm{kin}}$, and off-shell $\kappa_3(s) = 1 + e_6 + \frac{7}{3}c_{\mathrm{kin}} + \frac{2c_{\mathrm{kin}} s}{3 m_H^2}$.

### 1.3 Pure Dimension-6 Zero-Temperature Vacuum Phase Structure

$V_6(\phi) = -\frac{1}{2}\mu^2\phi^2 + \frac{1}{4}\lambda\phi^4 + \frac{1}{8}\eta\phi^6$ gives $\eta = \frac{\delta\kappa_3 m_H^2}{2 v^4}$, $V_6(v)/(m_H^2 v^2) = \frac{\delta\kappa_3}{16} - \frac{1}{8}$, $V_6''(0)/m_H^2 = \frac{3\delta\kappa_3}{8} - \frac{1}{2}$, and $u_{\mathrm{other}} = \phi_b^2/v^2 = 1 - \frac{4}{3\delta\kappa_3} \to 1^-$ asymptotically: unbounded below for $\kappa_3 < 1$; unique global EW minimum for $1 \le \kappa_3 < 7/3$; origin curvature flip $V_6''(0) = 0$ at $\kappa_3 = 7/3$; exact degeneracy $V_6(v) = V_6(0) = 0$ at $\kappa_3 = 3$ (barrier $m_H^2 v^2 / 54$ at $\phi_b = v/\sqrt{3}$); and metastable EW vacuum for $\kappa_3 > 3$.

---

## Theorem 2 — Destructive Interference, Finite-$m_t$ Form Factor, and Simultaneous Coupling-Shift Caveats

*Script:* `scripts/prove_theorem_2.py` · *Data:* `data/results_t2.json`

### 2.1 Heavy-Top LET for $gg\to HH$ and $gg\to HHH$

Expanding $\ln(1 + \kappa_t x + c_{tt} x^2 + c_{3t} x^3) + c_g x + \frac{c_{2g}}{2}x^2 + \frac{c_{3g}}{6}x^3$ gives $C_1 = \kappa_t + c_g$, $C_2 = 2 c_{tt} - \kappa_t^2 + c_{2g}$, and $C_3 = 6 c_{3t} - 6\kappa_t c_{tt} + 2\kappa_t^3 + c_{3g}$.
- **$gg\to HH$:** $\mathcal{A}_{HH}(\hat{s}) = C_1 \frac{3m_H^2 \kappa_3}{\hat{s} - m_H^2} + C_2$ (SM threshold zero at $4m_H^2$; $\mathcal{A}_{HH}(\infty) = -1$; zero crossing $\hat{s}_0 / m_H^2 = 3\kappa_3 + 1$). At $\sqrt{\hat{s}} = 4m_H \approx 500.5\,\mathrm{GeV}$ ($\mathcal{A}_{HH}^{\mathrm{SM}} = -4/5$), mimicking the SM amplitude requires $\kappa_3^{\mathrm{mimic}}(\kappa_t) = 5\kappa_t - 4/\kappa_t$ ($\kappa_t = 0.9 \mapsto 0.0556$, $\kappa_t = 1.1 \mapsto 1.864$) and $\kappa_3^{\mathrm{mimic}}(c_{tt}) = 1 - 10 c_{tt}$ ($c_{tt} = +0.1 \mapsto 0.0$, $-0.1 \mapsto 2.0$).
- **$gg\to HHH$:** Summing the 4 LET topologies gives $\mathcal{A}_{HHH}^{\mathrm{SM}} = 1/2$ at threshold ($s_{123} = 9m_H^2$), where $\mathcal{A}_{HHH}^{\mathrm{thr}}(\kappa_3,\kappa_4) = \frac{9}{8}\kappa_3^2 - 3\kappa_3 + \frac{3}{8}\kappa_4 + 2$ vanishes along $\kappa_4 = -3\kappa_3^2 + 8\kappa_3 - \frac{16}{3}$ (cross-section polynomial total degree `4`, degree `2` in $\kappa_4$; $|\partial\mathcal{A}/\partial\kappa_4|/|\partial\mathcal{A}/\partial\kappa_3|$ drops from `1/2` to `0.1543` at $s_{123} = 25m_H^2$).

### 2.2 VBF $W_L^+W_L^-\to HH$ High-Energy Growth

Via the Goldstone Equivalence Theorem, $\mathcal{M}(W_L^+W_L^-\to HH) = \frac{s}{v^2}(\kappa_V^2 - \kappa_{2V}) + \frac{3\kappa_V\kappa_3 m_H^2 s}{v^2(s - m_H^2)} + \dots$, cancelling at $\kappa_{2V} = \kappa_V^2$. In minimal composite Higgs ($\kappa_V^2 = 1 - \xi$, $\kappa_{2V} = 1 - 2\xi$), fixing $\kappa_V = 1$ gives $1 - \kappa_{2V} = 2\xi$ instead of $\xi$ — an **exact factor-of-2 bias** (cf. `arXiv:2602.23991v3` Figs. 3–4 and `#11249`).

### 2.3 Finite-$m_t$ 1-Loop Triangle Form Factor

Expanding $\arcsin(\sqrt{x})^2$ to $\mathcal{O}(x^7)$ (`y_s^14`, avoiding boundary truncation of the $x^3$ term) yields
$$
F_\triangle(\tau) = \tau[1 + (1-\tau)f(\tau)] = \frac{2}{3} + \frac{7}{45}x + \frac{4}{63}x^2 + \frac{52}{1575}x^3 + \frac{1024}{51975}x^4 + \mathcal{O}(x^5), \qquad x = \frac{\hat{s}}{4m_t^2} = \frac{1}{\tau},
$$
with relative $\mathcal{O}(x)$ coefficient `7/30`, exact $x^3$ coefficient **`52/1575`** (from $\frac{4}{35} - \frac{128}{1575} = \frac{52}{1575}$), and numerical error **`1.93e-17`** against 50-dps closed-form $F_\triangle$ at $x = 10^{-3}$ (ISO C++17 through $x^3$: `2.95e-14`). Direct 50-dps `mpmath` 2D Feynman-parameter $C_0$ quadrature matches closed-form $F_\triangle$ below $2m_t$ to **`6.362e-45`** (C++17 64-pt GL: **`5.609e-19`**). $F_\triangle(4m_H^2) = 0.773216$ (`1.160x` LET), peaking at `1.737x` LET at $3m_H$ before developing an absorptive imaginary part above $2m_t \approx 345\,\mathrm{GeV}$ that shifts the integrated $gg\to HH$ minimum to $\kappa_3 \approx 2.45$.

---

## Theorem 3 — Perturbative Partial-Wave Unitarity, Exact 2D $\mathcal{U}_2$ Boundary, and Complete $O(4)$ Inelastic Scales

*Script:* `scripts/prove_theorem_3.py` · *Data:* `data/results_t3.json`

1. **Lee–Quigg–Thacker $3\times 3$ Goldstone matrix (benchmark):** In basis $(W_L^+W_L^-, Z_L Z_L/\sqrt{2}, hh/\sqrt{2})$, $M/\lambda = \begin{pmatrix}4 & \sqrt{2} & \sqrt{2}\\ \sqrt{2} & 3 & 1\\ \sqrt{2} & 1 & 3\end{pmatrix}$ has exact eigenvalues $\{6, 2, 2\}$, giving $m_H^{\mathrm{LQT}} = 712.659\,\mathrm{GeV}$ ($|\mathrm{Re}\,a_0|\le 1/2$; `1007.853 GeV` for $|a_0|\le 1$).
2. **1D $hh\to hh$ slices (reproducing `arXiv:1704.02311` Eq. (29)):** Using $\int_{-1}^1[(t/m_H^2-1)^{-1}+(u/m_H^2-1)^{-1}]dc = -4\ln(x-3)/(x-4)$ (C++17 64-pt GL: `4.11e-19`),
   $$
   a_0^{hh\to hh}(x;\kappa_3,\kappa_4) = -\frac{3\lambda}{16\pi}\beta(x)\left[\kappa_4 - 3\kappa_3^2 h(x)\right], \qquad h(x) = \frac{2\ln(x-3)}{x-4} - \frac{1}{x-1} > 0, \quad x = s/m_H^2.
   $$
   At $x\to\infty$, $|\kappa_4| \le \kappa_4^{\max} = \frac{8\pi}{3\lambda_{\mathrm{SM}}} = \mathbf{64.874 \pm 0.114}$ (`arXiv:1704.02311`: `65`; uniform coupled-channel $|\kappa_4| \le 32.437$). At $\kappa_4 = 1$, peaking over $x > 4$ ($x^* = 5.5780$, $\sqrt{s} = 295.53\,\mathrm{GeV}$) yields $|\kappa_3| \le \mathbf{6.4613}$ (`arXiv:1704.02311`: `6.5`; $\kappa_4 = 0$: `6.4349` at $x^* = 5.5961$).
3. **NEW — Exact 2D finite-$s$ unitarity region $\mathcal{U}_2$ vs `arXiv:1704.02311` Eq. (29) and exact all-orders dim-6 window:** For $|\kappa_4| \le \kappa_4^{\max}$, $\sup_{x>4}|a_0^{hh\to hh}(x)| \le 1/2$ holds **if and only if**
   $$
   |\kappa_3| \le \kappa_3^{\max}(\kappa_4) \equiv \inf_{x>4}\sqrt{\frac{\kappa_4^{\max} + \kappa_4\,\beta(x)}{3\,\beta(x)\,h(x)}}.
   $$
   Because $\kappa_4\beta(x)$ enters with $+$ sign, $\kappa_3^{\max}(\kappa_4)$ increases monotonically across $[-\kappa_4^{\max}, +\kappa_4^{\max}]$:
   - $\kappa_4 = -64.874$: $\kappa_3^{\max} \to \mathbf{0}$ (analytic $x\to\infty$ limit $\sim\sqrt{\kappa_4^{\max}/(3\ln x)}$)
   - $\kappa_4 = -60$: `3.7102` (Eq. (29) corner $(6.4613, -60)$ gives $\max|a_0| = \mathbf{0.782 > 1/2}$)
   - $\kappa_4 = -30$: `5.5055` (Eq. (29) corner $(6.4613, -30)$ gives $\max|a_0| = \mathbf{0.635 > 1/2}$; C++17: `5.5054808`)
   - $\kappa_4 = 0$: `6.4349`; $\kappa_4 = 1$: `6.4613`; $\kappa_4 = +32.437$: `7.2030`
   - $\kappa_4 = +64.874$: **`7.8470`** at $x^* = 4.9653$ ($\sqrt{s} = 278.83\,\mathrm{GeV}$; **`+21.45%`** wider than Eq. (29); C++17: `7.8470348`)
   - Area ratio $\mathrm{Area}(\mathcal{U}_2)/\mathrm{Area}(\text{Eq. (29) rect}) = 1607.56 / 1676.69 = \mathbf{0.9588}$.
   - Along exact all-orders pure dim-6 $\kappa_4 = 6\kappa_3 - 5$ (vs DLGS Eqs. (30)–(31)'s linearized separate $|c_6|\le 0.71, 1.4$), the allowed interval is strongly asymmetric: **`[-5.2486, 7.3424]`**.
4. **NEW — Complete $O(4)$ inelastic matrices for $V_6$ and exact all-orders $V_6 + V_8$ (vs `arXiv:1902.05556v2`):**
   - Pure-Goldstone 10-state $3G\to 3G$ check: exact spectrum `{21/2: 3, 3: 7}`, $E_{\max}(|\delta\kappa_3|=1) = \mathbf{13.321 \pm 0.012\,\mathrm{TeV}}$ (`13.311 TeV` at $m_H=125, v=246\,\mathrm{GeV}$, matching Chang & Luty Eq. (2.20) `13.4 TeV`).
   - **Full 20-state $O(4)$ $(h, \pi_1, \pi_2, \pi_3)$ $3\to 3$ matrix of $V_6$:** exact spectrum **`{12: 4, 3: 16}`**, tightening $E_{\max}$ by $\sqrt{7/8} = 0.93541$ (`-6.46%`) to **`12.461 ± 0.011 TeV / |\delta\kappa_3|^{1/2}`**.
   - **Full $10\times 35$ $O(4)$ $2\to 4$ matrix of $V_6$:** exact $\max\sigma^2 = 216$, giving **`14.818 ± 0.013 TeV / |\delta\kappa_3|^{1/2}`** (weaker than $3\to 3$; pure $h^3\to h^3$ is `15.762 TeV`, $hh\to h^4$ is `22.290 TeV`, $hh\to h^3$ is `32.779 TeV / |\delta\kappa_3|`).
   - **Exact all-orders $V_6 + V_8$ ($\tilde{e}_6 = 4\delta\kappa_3 - \frac{1}{2}\delta\kappa_4$, $\tilde{e}_8 = \frac{1}{4}\delta\kappa_4 - \frac{3}{2}\delta\kappa_3$):** Complete 35-state $O(4)$ $4\to 4$ spectrum of $V_8$ is **`{120: 1, 60: 9, 12: 25}`** (vs single-species $Z_L^4\to Z_L^4$ `105/2`, `6.072 TeV`, matching Chang & Luty Table 1 `6.1 TeV`), tightening $4\to 4$ by $(7/16)^{1/4} = 0.8133$ (`-18.67%`) to **`4.938 TeV / |\delta\kappa_3 - \delta\kappa_4/6|^{1/4}`**. Including the $O(v^2)$ 6-point term of $V_8$ in the 20-state $3\to 3$ matrix yields (assuming no dim-10+ cancellations):

| Benchmark $(\delta\kappa_3, \delta\kappa_4)$ | $(\tilde{e}_6, \tilde{e}_8)$ | $E_{\max}^{3G\to 3G}$ [TeV] | $E_{\max}^{O(4)\,3\to 3}$ [TeV] | $E_{\max}^{O(4)\,4\to 4}$ [TeV] |
| --- | --- | --- | --- | --- |
| Pure dim-6 $(1, 6)$ | $(1, 0)$ | `13.321` | `12.461` | — |
| Mismatch $(1, 0)$ | $(4, -1.5)$ | `13.321` | **`3.532`** | `4.938` |
| Run 2 HH $(5.1, 0)$ ($\kappa_3=6.1, \kappa_4=1$) | $(20.4, -7.65)$ | `5.899` | **`1.564`** | `3.286` |
| Run 2 HH dim-6 $(5.1, 30.6)$ | $(5.1, 0)$ | `5.899` | `5.518` | — |
| CMS `HHH -> 6b` $(0, 184)$ ($\kappa_4=185$) | $(-92, 46)$ | — | **`0.616`** | **`2.098`** |
| HL-LHC S3 $(0, 98)$ ($\kappa_4=99$) | $(-49, 24.5)$ | — | **`0.844`** | **`2.456`** |

---

## Theorem 4 — Single-Higgs 1-Loop Sensitivity (Process-Dependent $C_1$ + $\delta Z_H$), Coleman–Weinberg Shift, and 2-Loop SM RGEs

*Script:* `scripts/prove_theorem_4.py` · *Data:* `data/results_t4.json`

1. **Single-Higgs 1-loop EW sensitivity (`arXiv:1607.04251v3` Eqs. (2.2), (2.4)–(2.8), Tables 1–2):** Evaluating $I_B = \int_0^1 \frac{x(1-x)}{1-x+x^2}\,dx = \frac{2\pi}{3\sqrt{3}} - 1 = 0.20919957615615$ (C++17 64-pt GL: `1.94e-19`) gives $\delta Z_H = -\frac{9 G_F m_H^2}{16\sqrt{2}\pi^2} I_B = \mathbf{-1.53648\times 10^{-3}}$ at $125\,\mathrm{GeV}$ (matching DGMP `-1.536e-3`) and $\mathbf{-1.53968\times 10^{-3}}$ at PDG 2026 $125.13\,\mathrm{GeV}$, with $Z_H = (1 - \kappa_\lambda^2\delta Z_H)^{-1}$. Crucially, the total relative shift $\delta\Sigma_{\lambda_3} = Z_H - (1 + \delta Z_H) + (Z_H\kappa_\lambda - 1) C_1^i \simeq (\kappa_\lambda - 1) C_1^i + (\kappa_\lambda^2 - 1) C_2$ is **process-dependent**, NOT universally `-3.70%`: the universal $\delta Z_H(\kappa_3^2 - 1) = -3.69\%$ (exact `Z_H - (1+dZH) = -3.55%`) is only one term. At $\kappa_3 = 5$ ($m_H = 125\,\mathrm{GeV}$, 13 TeV Table 2 $C_1^\sigma$):

| Mode | $C_1$ [%] | Eq. (2.6) exact [%] | Eq. (2.7) [%] | Linear [%] |
| --- | --- | --- | --- | --- |
| `ggF` | `0.66` | **`-1.028`** | `-0.911` | `-1.048` |
| `VBF` | `0.64` | **`-1.104`** | `-0.991` | `-1.128` |
| `WH` | `1.03` | **`+0.384`** | `+0.569` | `+0.432` |
| `ZH` | `1.19` | **`+0.994`** | `+1.209` | `+1.072` |
| `ttH` | `3.51` | **`+9.845`** | `+10.489` | `+10.352` |
| $H\to\gamma\gamma$ / $ZZ$ / $WW$ / $f\bar{f}$ / $gg$ | `0.49` / `0.83` / `0.73` / `0` / `0.66` | `-1.68` / `-0.38` / `-0.76` / `-3.55` / `-1.03` | — | `-1.73` / `-0.37` / `-0.77` / `-3.69` / `-1.05` |

   (PDG 2026 $125.13\,\mathrm{GeV}$ shifts all entries by $\le 0.008$ percentage points; C++17 Eq. (2.6): `ttH +9.8453%`, `ZH +0.9944%`.) The opposite-sign cancellation in `ggF`/`VBF` versus `+9.85%` in `ttH` and `+0.99%` in `ZH` drives multi-channel single-Higgs sensitivity to $\kappa_3$, though floating $\kappa_i$ modifiers in profiled fits still absorb part of the shift.
2. **1-loop heavy-top Coleman–Weinberg shift:** Scale-independent once $(v, m_H)$ are fixed at zero momentum: $\delta\lambda_3/\lambda_3^{\mathrm{tree}} = -m_t^4/(\pi^2 m_H^2 v^2) = \mathbf{-9.456 \pm 0.089\%}$ and $\delta\lambda_4/\lambda_4^{\mathrm{tree}} = -4m_t^4/(\pi^2 m_H^2 v^2) = \mathbf{-37.823 \pm 0.357\%}$.
3. **1-/2-loop SM $\overline{\mathrm{MS}}$ RGE running** (`arXiv:1307.3536` Eqs. (55), (57)–(60) at $\mu_0 = M_t = 173.34\,\mathrm{GeV}$, RK4 `1200` vs `2400` diff `8.34e-14`): 1-loop $\Lambda_I = 9.162\times 10^7\,\mathrm{GeV}$; 2-loop $\Lambda_I = \mathbf{4.765\times 10^9\,\mathrm{GeV}}$ ($\log_{10} = 9.678036$, $\lambda(M_{\mathrm{Pl}}) = -0.015079$), shifting between $5.55\times 10^8$ and $1.16\times 10^{11}\,\mathrm{GeV}$ for $\Delta y_t = \pm 0.0058$.

---

## Theorem 5 — Statistical Synthesis, $gg\to HHH$ Degeneracy Valley, HL-LHC Reconciliation, and Unitarity Gap

*Script:* `scripts/prove_theorem_5.py` · *Data:* `data/results_t5.json`, `data/published_bounds.json`

- **Certified 80-dps $\chi^2$ thresholds:** $\Delta\chi^2_{1\mathrm{dof},95\%} = 3.8414588206941$, $\Delta\chi^2_{2\mathrm{dof},95\%} = 5.9914645471080$ (ratio `1.55968`).
- **13 TeV LO $gg\to HHH$ polynomial (`arXiv:2611.33105v1` Eqs. (2.2)–(2.12)):** At SM Yukawas, $R_{\min} = 0.1276 > 0$ at `(2.1, 7.374)`. Sweeping $\kappa_3 \in [-0.71, 6.1]$ shifts the $\kappa_4$ slice minimum from `-8.899` through `+3.715` ($\kappa_3 = 1$) and `+7.774` ($\kappa_3 = 3$) to `-8.720` ($\kappa_3 = 6.1$). At CMS's $\kappa_4 = 185$, LO gives `559.6` vs CMS `588x SM` (`-4.8%`).
- **ATLAS H+HH profiling (`arXiv:2608.07332v1`):** Profiling over $(\kappa_V, \kappa_t, \kappa_b, \kappa_\tau)$ shifts observed best fit `1.3 -> 0.6` (`[-1.5, 6.5] -> [-2.1, 5.9]`).
- **HL-LHC `3 ab^-1` S3 reconciliation (`arXiv:2504.00672v1` Table 2):** Naive quadrature `6.364 sigma` falls `-16.3%` below published `7.6 sigma`; best-channel symmetry across both experiments (`bbtt 3.8`, `bbaa 2.6`, `4b-res 1.3`, `4b-boost 2.2`, `ML 1.0`, `bbll 0.5`) yields **`7.613 sigma`** (`0.17%` agreement; $\kappa_3$ precision `-26%/+29%`).
- **Unitarity & EFT-validity gap:** Run 2 HH `[-0.71, 6.1]` sits strictly inside $|\kappa_3| \le 6.4613$ (though a pure-potential $(V_6+V_8)$ interpretation with $\kappa_4 = 1$ forces $E_{\max} \le 1.564\,\mathrm{TeV}$). CMS `HHH -> 6b` `[-177, 185]` remains `2.852x` above $|\kappa_4| \le 64.874$ (and HL-LHC S3 `[-92, 99]` is `1.526x` above), with SMEFT $(V_6+V_8)$ $3\to 3$ cutoffs **`615.7 GeV`** and **`843.6 GeV`** (`4\to 4`: `2.098` and `2.456 TeV`), motivating multi-channel HL-LHC searches and FCC-hh (`arXiv:2407.03015v3`) / `10 TeV` muon colliders (`arXiv:2609.08392v1`).

---

## Independent ISO C++17 Cross-Check & Dynamic Primary-Source Audit

Compiled strictly with `g++ -std=c++17 -O2 -Wall -Wextra -Werror` (`scripts/crosscheck.cpp`, `data/results_cpp.json`, zero external dependencies; **all `std::fabsl` replaced with ISO C++17 `std::fabs`** for portable `g++ 13.3` / `14.3` compilation):
- T1: `v_GeV`, `lambda_SM`, `lambda3_SM`, `lambda4_SM` inside Arb enclosures (`< 0.01 * rad`); `dim-6 dk4/dk3 = 6.0`.
- T2: `F_tri(4m_H^2)` matches 64-pt GL Feynman $C_0$ to `5.61e-19`, Python `mpmath` to `< 1e-12`; small-$x$ series through $x^3$ (`52/1575`) matches exact $F_\triangle$ at $x=10^{-3}$ to `2.95e-14`.
- T3: Jacobi $3\times 3$ LQT max eig `6`, `m_H^LQT = 712.6595 GeV`, `|k_4| <= 64.8741`, `t+u` GL `4.11e-19`, `|k_3|(k_4=1) <= 6.4613`, $\mathcal{U}_2$ `|k_3|(+\kappa_4^{\max}) = 7.8470348`, `|k_3|(-30) = 5.5054808`.
- T4: `I_B` GL `1.94e-19`, `delta Z_H = -0.00153968`, DGMP Eq. (2.6) `ttH = +9.8453%`, `ZH = +0.9944%`, `CW d3 = -0.094556`, 2-loop RK4 `log10(Lambda_I) = 9.678036`.
- T5: `chi2_1dof_95 = 3.841458820694126`, `chi2_2dof_95 = 5.991464547107982`.

Dynamic audit (`data/audit_report.json`): **`14` calculated checks (`9` flagged, zero hardcoded booleans)** and **`26` manual-reading entries**, surfacing `AUD-01`, `AUD-05`–`AUD-11`, and `AUD-14`.
