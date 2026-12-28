# PC-168: Certified Analytical, Numerical, and Primary-Source Partial Result on the Trilinear and Quartic Higgs Self-Couplings

## Scope and Honest Status

Problem **PC-168** (`PC-000168`) asks for the trilinear ($\lambda_3$) and quartic ($\lambda_4$) Higgs self-couplings at the electroweak minimum and whether they agree with the Standard Model (SM) predictions fixed by $(m_H, v)$. That question remains **strictly open** experimentally: as of December 2026, direct di-Higgs ($HH$) searches at the LHC have not yet observed SM $HH$ production ($\mu_{HH} = 0.8^{+0.9}_{-0.7}$, $1.1\sigma$ observed / $1.3\sigma$ expected in `arXiv:2602.23991v3`, *Phys. Rev. Lett.* 137, 131803 (2026)), and triple-Higgs ($HHH$) production remains over two orders of magnitude above the SM rate ($\mu_{HHH} < 588$ observed / $572$ expected in `arXiv:2607.05145v3`).

We establish **five certified analytical/numerical theorems**, an **independent ISO C++17 `long double` cross-check**, and a **dynamic primary-source audit** covering 45 downloaded PDFs (all 4 card sources, PDG 2026 dated 1 June 2026, and arXiv papers through 19 December 2026). All interval bounds propagate experimental uncertainties via 80-dps `python-flint` Arb balls, and no digitized contour points are invented.

---

## Theorem 1 — SM Potential, Conventions, SMEFT/HEFT Mapping, and Dim-6 Vacuum Structure

*Script:* `scripts/prove_theorem_1.py` · *Data:* `data/results_t1.json`

### 1.1 Exact SM Potential and PDG 2026 Values

Writing the SM doublet in unitary gauge as $\Phi = \frac{1}{\sqrt{2}}(0,\,v+h)^\top$ with $V(\Phi) = -\mu^2(\Phi^\dagger\Phi) + \lambda(\Phi^\dagger\Phi)^2$, exact minimization $V'(v) = 0$ yields $\mu^2 = \lambda v^2$, $m_H^2 = 2\lambda v^2$, and
$$
V_{\mathrm{SM}}(h) = -\frac{m_H^2 v^2}{8} + \frac{1}{2} m_H^2 h^2 + \frac{m_H^2}{2v} h^3 + \frac{m_H^2}{8v^2} h^4.
$$
To prevent convention mismatches across the literature, we verify both standard parameterizations symbolically:
- **Lagrangian convention** ($\mathcal{L} \supset -\lambda_3 h^3 - \lambda_4 h^4$): $\lambda_3^{\mathrm{SM}} = m_H^2/(2v) = \lambda v$, $\lambda_4^{\mathrm{SM}} = m_H^2/(8v^2) = \lambda/4$, with $\lambda_3^{\mathrm{SM}}/v = \lambda$.
- **Feynman-rule convention** (PDG 2026 Eq. (11.8)): $-i\,3!\,\lambda_3 = -i\,3m_H^2/v$ and $-i\,4!\,\lambda_4 = -i\,3m_H^2/v^2 = -i\,6\lambda$.

Propagating PDG 2026 inputs — $m_H = 125.13 \pm 0.11\,\mathrm{GeV}$ (Sec. 10.4.2 Eq. (10.34)) and $G_F/(\hbar c)^3 = 1.1663785(6)\times 10^{-5}\,\mathrm{GeV}^{-2}$ (Physical Constants table; note the updated final digit relative to earlier $7(6)$) — with 80-dps outward-rounded Arb balls gives:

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

Extending the potential by $\Delta V = \frac{e_6\lambda}{v^2}(\Phi^\dagger\Phi)^3 + \frac{e_8\lambda}{v^4}(\Phi^\dagger\Phi)^4$ (where $e_6 = -2 C_H v^4/(m_H^2 \Lambda^2)$ in Warsaw basis and $e_6 = +c_6$ in SILH convention) and re-solving for $(\mu^2, \lambda)$ at fixed physical $(v, m_H^2)$ yields:
- **Pure dimension-6 ($e_8 = 0$):** $\kappa_3 = \frac{5e_6 + 2}{3e_6 + 2}$ and $\kappa_4 = \frac{15e_6 + 2}{3e_6 + 2}$, so $\delta\kappa_4 \equiv \kappa_4 - 1 = 6\,\delta\kappa_3$ **identically to all orders in $e_6$**, accompanied by 5- and 6-point contact terms $c_5 = \frac{3m_H^2}{8v^3}\delta\kappa_3$ and $c_6 = \frac{m_H^2}{16v^4}\delta\kappa_3$.
- **Pure dimension-8 ($e_6 = 0$):** $\kappa_3 = \frac{7e_8 + 2}{3e_8 + 2}$ and $\kappa_4 = \frac{35e_8 + 2}{3e_8 + 2}$, so $\delta\kappa_4 = 8\,\delta\kappa_3$ **identically to all orders in $e_8$**. The linear Jacobian $\partial(\delta\kappa_3,\delta\kappa_4)/\partial(e_6, e_8)|_0$ has determinant `4` $\neq 0$, so $(\mathcal{O}_6, \mathcal{O}_8)$ span arbitrary $(\kappa_3, \kappa_4)$ while pure dim-6 locks $\delta\kappa_4 = 6\,\delta\kappa_3$ (and HEFT treats $\kappa_3, \kappa_4$ as independent).
- **Kinetic operator** $c_{\mathrm{kin}} = (C_{H\square} - \frac{1}{4}C_{HD})v^2/\Lambda^2$ at $C_{HD} = 0$ (fixed $G_F$): both canonical field redefinition $h(h_c) = h_c + c_{\mathrm{kin}}(h_c + h_c^2/v + h_c^3/(3v^2))$ and direct momentum-space Feynman rules verify
  $$
  \kappa_3^{\text{on-shell}} = 1 + e_6 + 3 c_{\mathrm{kin}}, \qquad \kappa_4^{\mathrm{canon}} = 1 + 6 e_6 + \frac{50}{3} c_{\mathrm{kin}},
  $$
  with off-shell $h^*(s)\to hh$ shift $\kappa_3(s) = 1 + e_6 + \frac{7}{3}c_{\mathrm{kin}} + \frac{2c_{\mathrm{kin}} s}{3 m_H^2}$.

### 1.3 Pure Dimension-6 Zero-Temperature Vacuum Phase Structure

Rewriting $V_6(\phi) = -\frac{1}{2}\mu^2\phi^2 + \frac{1}{4}\lambda\phi^4 + \frac{1}{8}\eta\phi^6$ in terms of $(v, m_H, \delta\kappa_3)$ gives $\eta = \frac{\delta\kappa_3 m_H^2}{2 v^4}$, $V_6(v)/(m_H^2 v^2) = \frac{\delta\kappa_3}{16} - \frac{1}{8}$, and $V_6''(0)/m_H^2 = \frac{3\delta\kappa_3}{8} - \frac{1}{2}$. The non-trivial stationary point sits at $u_{\mathrm{other}} = \phi_b^2/v^2 = 1 - \frac{4}{3\delta\kappa_3}$ (approaching $1^-$ only as $\delta\kappa_3 \to +\infty$). Consequently:
- $\kappa_3 < 1$: $\eta < 0$, potential unbounded from below at large $\phi$ (requires higher-dimension stabilization).
- $1 \le \kappa_3 < 7/3$: $\phi = 0$ is a local maximum; $\phi = v$ is the unique global minimum.
- $7/3 < \kappa_3 < 3$: $V_6''(0) > 0$ (origin turns into a local minimum), separated from the still-deeper EW vacuum ($V_6(v) < 0$) by a barrier at $\phi_b = v\sqrt{1 - 4/(3\delta\kappa_3)}$.
- $\kappa_3 = 3$ ($\delta\kappa_3 = 2$): exact degeneracy $V_6(v) = V_6(0) = 0$ with symmetric barrier $V_b = m_H^2 v^2 / 54$ at $\phi_b = v/\sqrt{3}$; for $\kappa_3 > 3$, the EW minimum is metastable relative to $\phi = 0$.

---

## Theorem 2 — Destructive Interference, Finite-$m_t$ Form Factor, and Simultaneous Coupling-Shift Caveats

*Script:* `scripts/prove_theorem_2.py` · *Data:* `data/results_t2.json`

### 2.1 Heavy-Top LET for $gg\to HH$ and $gg\to HHH$

Expanding $\ln(1 + \kappa_t x + c_{tt} x^2 + c_{3t} x^3) + c_g x + \frac{c_{2g}}{2}x^2 + \frac{c_{3g}}{6}x^3$ yields effective couplings $C_1 = \kappa_t + c_g$, $C_2 = 2 c_{tt} - \kappa_t^2 + c_{2g}$, and $C_3 = 6 c_{3t} - 6\kappa_t c_{tt} + 2\kappa_t^3 + c_{3g}$.
- **$gg\to HH$:** $\mathcal{A}_{HH}(\hat{s}) = C_1 \frac{3m_H^2 \kappa_3}{\hat{s} - m_H^2} + C_2$. In the SM ($C_1 = 1, C_2 = -1, \kappa_3 = 1$), $\mathcal{A}_{HH}(4m_H^2) = 0$ identically (exact threshold cancellation), $\mathcal{A}_{HH}(\infty) = -1$, and the zero crossing shifts as $\hat{s}_0 / m_H^2 = 3\kappa_3 + 1$.
- **Simultaneous coupling-shift caveat (`gg->HH`):** At a representative momentum $\sqrt{\hat{s}} = 4m_H \approx 500.5\,\mathrm{GeV}$ ($\mathcal{A}_{HH}^{\mathrm{SM}} = -4/5$), mimicking the SM amplitude under a shifted top Yukawa or $t\bar{t}hh$ contact coupling requires
  $$
  \kappa_3^{\mathrm{mimic}}(\kappa_t) = 5\kappa_t - \frac{4}{\kappa_t}, \qquad \kappa_3^{\mathrm{mimic}}(c_{tt}) = 1 - 10 c_{tt}.
  $$
  A $-10\%$ shift ($\kappa_t = 0.9$) maps $\kappa_3 = 1 \to 0.0556$; $\kappa_t = 1.1$ maps $\kappa_3 \to 1.864$; and $c_{tt} = +0.1$ ($-0.1$) maps $\kappa_3 \to 0.0$ ($2.0$). Thus 1D $\kappa_\lambda$ scans fixing $\kappa_t = 1, c_{tt} = 0$ cannot be read as model-independent limits when those couplings float.
- **$gg\to HHH$:** Summing the 4 LET topologies gives $\mathcal{A}_{HHH}^{\mathrm{SM}} = 1/2$ at threshold ($s_{12}=s_{13}=s_{23}=4m_H^2$, $s_{123}=9m_H^2$), where
  $$
  \mathcal{A}_{HHH}^{\mathrm{thr}}(\kappa_3,\kappa_4) = \frac{9}{8}\kappa_3^2 - 3\kappa_3 + \frac{3}{8}\kappa_4 + 2,
  $$
  vanishing identically along the quadratic degeneracy valley $\kappa_4 = -3\kappa_3^2 + 8\kappa_3 - \frac{16}{3}$. The cross-section ratio $|\mathcal{A}_{HHH}|^2/|\mathcal{A}_{HHH}^{\mathrm{SM}}|^2$ has total degree `4` (degree `2` in $\kappa_4$). At $s_{123} = 25m_H^2$ (symmetric Dalitz point), $|\partial\mathcal{A}/\partial\kappa_4| / |\partial\mathcal{A}/\partial\kappa_3|$ drops from `1/2` (threshold) to `0.1543`.

### 2.2 VBF $W_L^+W_L^-\to HH$ High-Energy Growth

Via the Goldstone Equivalence Theorem, $\mathcal{M}(W_L^+W_L^-\to HH) = \frac{s}{v^2}(\kappa_V^2 - \kappa_{2V}) + \frac{3\kappa_V\kappa_3 m_H^2 s}{v^2(s - m_H^2)} + \dots$, cancelling exactly at $\kappa_{2V} = \kappa_V^2$. In minimal composite Higgs ($\kappa_V^2 = 1 - \xi$, $\kappa_{2V} = 1 - 2\xi$), $\kappa_V^2 - \kappa_{2V} = \xi$, whereas a 1D scan fixing $\kappa_V = 1$ yields $1 - \kappa_{2V} = 2\xi$ — an **exact factor-of-2 bias**, confirming the simultaneous-coupling caveat in `arXiv:2602.23991v3` Figs. 3–4 (compare `#11249`).

### 2.3 Finite-$m_t$ 1-Loop Triangle Form Factor

SymPy expands $F_\triangle(\tau) = \tau[1 + (1-\tau)f(\tau)]$ ($\tau = 4m_t^2/\hat{s}$) as $\frac{2}{3} + \frac{7}{45}x + \frac{4}{63}x^2 + \frac{4}{35}x^3 + \dots$ ($x = \hat{s}/(4m_t^2)$), verifying relative $\mathcal{O}(x)$ coefficient `7/30`. Direct 50-dps `mpmath` 2D Feynman-parameter $C_0$ quadrature matches closed-form $F_\triangle$ below $2m_t$ to **`6.362e-45`** (and ISO C++17 64-pt GL matches to **`5.609e-19`**); $F_\triangle(4m_H^2) = 0.773216$ ($1.160\times$ LET), rising to $|F_\triangle| = 1.737\times$ LET at $3m_H$ before developing an absorptive imaginary part above $2m_t \approx 345\,\mathrm{GeV}$ that shifts the integrated $gg\to HH$ minimum from $\kappa_3 = 1$ to $\kappa_3 \approx 2.45$.

---

## Theorem 3 — Perturbative Partial-Wave Unitarity and Scale of New Physics

*Script:* `scripts/prove_theorem_3.py` · *Data:* `data/results_t3.json`

1. **Lee–Quigg–Thacker $3\times 3$ coupled Goldstone matrix** in the normalized basis $(W_L^+W_L^-,\,Z_L Z_L/\sqrt{2},\,hh/\sqrt{2})$: $M/\lambda = \begin{pmatrix}4 & \sqrt{2} & \sqrt{2}\\ \sqrt{2} & 3 & 1\\ \sqrt{2} & 1 & 3\end{pmatrix}$ has exact eigenvalues $\{6,\,2,\,2\}$, giving $m_H^{\mathrm{LQT}} = 712.659\,\mathrm{GeV}$ for $|\mathrm{Re}\,a_0|\le 1/2$ (`1007.853 GeV` for $|a_0|\le 1$).
2. **Asymptotic $hh\to hh$ quartic bound** ($a_0 = \frac{\beta}{64\pi}\int_{-1}^1 \mathcal{M}\,dc \to -\frac{3\lambda\kappa_4}{16\pi}$): $|\mathrm{Re}\,a_0| \le 1/2 \implies |\kappa_4| \le \frac{8\pi}{3\lambda_{\mathrm{SM}}} = \mathbf{64.874 \pm 0.114}$ (`129.749` for $|a_0|\le 1$; uniform coupled-channel $|\kappa_4| \le 32.437$), matching `arXiv:1704.02311` Eq. (29) (`65`).
3. **Exact finite-$s$ $hh\to hh$ trilinear bound:** Using $\int_{-1}^1[(t/m_H^2-1)^{-1}+(u/m_H^2-1)^{-1}]dc = -4\ln(x-3)/(x-4)$ ($x = s/m_H^2$, verified to `4.11e-19` by C++17 64-pt GL),
   $$
   a_0^{hh\to hh}(x) = -\frac{3m_H^2}{32\pi v^2}\sqrt{1 - \frac{4}{x}}\left[\kappa_4 + 3\kappa_3^2\left(\frac{1}{x-1} - \frac{2\ln(x-3)}{x-4}\right)\right].
   $$
   Maximizing $|a_0|$ over all $x > 4$ at $\kappa_4 = 1$ yields the peak at $x^* = 5.5961$ ($\sqrt{s} = 296.01\,\mathrm{GeV}$) and $|\kappa_3| \le \mathbf{6.4613}$ (`arXiv:1704.02311`: `6.5`; `k4=0` gives `6.4349`). Enforcing dim-6 SMEFT $\kappa_4 = 6\kappa_3 - 5$ breaks $\kappa_3 \to -\kappa_3$ symmetry, yielding **`[-5.2486, 7.3424]`**.
4. **Chang–Luty inelastic $2\to n$ / $3\to 3$ breakdown scale:** Expanding $V_6 = \frac{\delta\kappa_3 m_H^2}{2v^4}(\Phi^\dagger\Phi)^3$ in the $O(4)$-symmetric Goldstone basis gives the $3\to 3$ singlet matrix $\begin{pmatrix}15/2 & 9/2\\ 9/2 & 15/2\end{pmatrix}$ ($\max\mathrm{eig} = 12$) and exact unitarity cutoff (for $|\delta\kappa_3| = 1$): `12.461 +/- 0.011 TeV` ($O(4)$ $3\to 3$, scaling as $|\delta\kappa_3|^{-1/2}$; matching Chang–Luty `arXiv:1902.05556` `~13 TeV`), `15.762 TeV` (pure $h^6$ $3\to 3$), `22.290 TeV` ($hh\to h^4$), and `32.779 TeV` ($hh\to h^3$, scaling as $|\delta\kappa_3|^{-1}$).

---

## Theorem 4 — Single-Higgs 1-Loop Sensitivity, Coleman–Weinberg Shift, and 2-Loop SM RGEs

*Script:* `scripts/prove_theorem_4.py` · *Data:* `data/results_t4.json`

1. **Universal single-Higgs residue shift** (`arXiv:1607.04251v3`): Evaluating $I_B = \int_0^1 \frac{x(1-x)}{1-x+x^2}\,dx = \frac{2\pi}{3\sqrt{3}} - 1 = 0.20919957615615$ analytically (verified to `1.94e-19` by C++17 64-pt GL) gives $\delta Z_H = -\frac{9 G_F m_H^2}{16\sqrt{2}\pi^2} I_B = \mathbf{-1.53648\times 10^{-3}}$ at $m_H = 125\,\mathrm{GeV}$ (matching DGMP `-1.536e-3`) and $\mathbf{-1.53968\times 10^{-3}}$ at PDG 2026 $125.13\,\mathrm{GeV}$. At $\kappa_3 = 5$, the universal $(\kappa_3^2-1)\delta Z_H$ term shifts all single-Higgs rates by only `-3.70%` (comparable to a `1.85%` shift in $\kappa_V, \kappa_F,$ or $\kappa_g$), explaining why profiling other couplings absorbs single-Higgs $\kappa_\lambda$ sensitivity.
2. **1-loop heavy-top Coleman–Weinberg shift:** Re-minimizing $V_{\mathrm{eff}}(\phi)$ at fixed zero-momentum $(v, m_H)$ cancels the renormalization scale $Q$ identically and yields $\delta\lambda_3/\lambda_3^{\mathrm{tree}} = -\frac{m_t^4}{\pi^2 m_H^2 v^2} = \mathbf{-9.456 \pm 0.089\%}$ and $\delta\lambda_4/\lambda_4^{\mathrm{tree}} = -\frac{4m_t^4}{\pi^2 m_H^2 v^2} = \mathbf{-37.823 \pm 0.357\%}$ (exactly $4\times$ larger).
3. **1-/2-loop SM $\overline{\mathrm{MS}}$ RGE running** (`arXiv:1307.3536` Eqs. (55), (57)–(60) benchmark at $\mu_0 = M_t = 173.34\,\mathrm{GeV}$): RK4 integration (`1200` vs `2400` steps max diff `8.34e-14`) gives $\Lambda_I = 9.162\times 10^7\,\mathrm{GeV}$ ($\log_{10} = 7.962$) at 1-loop and $\Lambda_I = \mathbf{4.765\times 10^9\,\mathrm{GeV}}$ ($\log_{10} = 9.678036$, $\lambda(M_{\mathrm{Pl}}) = -0.015079$) at 2-loop, shifting between $5.55\times 10^8$ and $1.16\times 10^{11}\,\mathrm{GeV}$ under $\Delta y_t = \pm 0.0058$ ($\approx \pm 1\,\mathrm{GeV}$ in $m_t$). This SM high-scale crossing assumes $\kappa_3 = \kappa_4 = 1$ at the EW scale and is distinct from BSM EW-scale stability bounds in Theorem 1.

---

## Theorem 5 — Statistical Synthesis, $gg\to HHH$ Degeneracy Valley, HL-LHC Reconciliation, and Unitarity Gap

*Script:* `scripts/prove_theorem_5.py` · *Data:* `data/results_t5.json`, `data/published_bounds.json`

- **Certified 80-dps $\chi^2$ thresholds:** $\Delta\chi^2_{1\mathrm{dof},95\%} = 3.8414588206941$, $\Delta\chi^2_{2\mathrm{dof},95\%} = 5.9914645471080$ (ratio `1.55968`), explaining why 2D $(\kappa_3, \kappa_4)$ and $(\kappa_3, \kappa_{2V})$ contours are wider than 1D slices.
- **13 TeV LO $gg\to HHH$ polynomial (`arXiv:2611.33105v1` Eqs. (2.2)–(2.12)):** At SM Yukawas, the inclusive ratio has global minimum $R_{\min} = 0.1276 > 0$ at $(\kappa_3, \kappa_4) = (2.1,\,7.374)$. Shifting $\kappa_3$ across the ATLAS+CMS HH 95% CL interval `[-0.71, 6.1]` translates the $\kappa_4$ slice minimum from `-8.899` ($\kappa_3 = -0.71$) through `+3.715` ($\kappa_3 = 1$) and `+7.774` ($\kappa_3 = 3$) to `-8.720` ($\kappa_3 = 6.1$). At CMS's observed $\kappa_4 = 185$, the LO polynomial gives `559.6` vs CMS `588x SM` (`-4.8%`, reflecting acceptance/efficiency, K-factor, and $\kappa_4$ $HH$ effects).
- **ATLAS+CMS Run 2 HH (`arXiv:2602.23991v3`), ATLAS H+HH (`arXiv:2608.07332v1`), and CMS HHH (`arXiv:2607.05145v3`):**
  - ATLAS H+HH generic profiling over $(\kappa_V,\kappa_t,\kappa_b,\kappa_\tau)$ shifts the observed best fit from `1.3` to `0.6` (`-0.7`) and 95% CL from `[-1.5, 6.5]` to `[-2.1, 5.9]` (expected 68% CL `[-0.44, 4.64]` $\to$ `[-0.49, 4.96]`).
  - **HL-LHC `3 ab^-1` S3 (`arXiv:2504.00672v1` Table 2):** Naive quadrature $\sqrt{4.5^2+4.5^2} = 6.364\sigma$ falls `-16.3%` below the published `7.6 sigma` combined significance, whereas adopting best-channel symmetry across both experiments (`bbtt 3.8`, `bbaa 2.6`, `4b-res 1.3`, `4b-boost 2.2`, `ML 1.0`, `bbll 0.5`) yields $\sqrt{2\times 28.98} = \mathbf{7.613\sigma}$ (`0.17%` agreement!), with $\kappa_3$ precision **`-26% / +29%`**.
  - **Unitarity gap:** Current Run 2 HH `[-0.71, 6.1]` now lies **strictly inside** the $hh\to hh$ partial-wave unitarity limit ($|\kappa_3|_{\max} = 6.1 < 6.4613$). In contrast, CMS `HHH -> 6b` `[-177, 185]` remains **`2.852x` above** $|\kappa_4| \le 64.874$, and even single-experiment HL-LHC S3 `[-92, 99]` remains **`1.526x` above** `64.874` — motivating combined HL-LHC multi-channel searches and future $100\,\mathrm{TeV}$ colliders (HHH Whitepaper `arXiv:2407.03015v3`: FCC-hh `30 ab^-1` $\kappa_4 \in [-3, 13]$ profiling over $\kappa_3$) alongside $10\,\mathrm{TeV}$ muon colliders (`arXiv:2609.08392v1`: `~5%` precision on $\kappa_3$ with $2\times 10\,\mathrm{ab}^{-1}$).

---

## Independent ISO C++17 Cross-Check & Dynamic Primary-Source Audit

Compiled with `g++ -std=c++17 -O2 -Wall -Wextra -Werror` (`scripts/crosscheck.cpp`, `data/results_cpp.json`, zero external dependencies):
- T1: `v_GeV`, `lambda_SM`, `lambda3_SM`, `lambda4_SM` agree to `< 1e-12`; `dim-6 dk4/dk3 = 6.0`.
- T2: `F_tri(4m_H^2)` matches 64-pt GL Feynman $C_0$ to `5.61e-19`, and Python `mpmath` to `< 1e-12`.
- T3: Jacobi $3\times 3$ LQT max eig `6`, `m_H^LQT = 712.6595 GeV`, `|k_4| <= 64.8741`, `t+u` GL check `4.11e-19`, `|k_3| <= 6.4613`.
- T4: `I_B` GL check `1.94e-19`, `delta Z_H = -0.00153968`, `CW d3 = -0.094556`, 2-loop RK4 `log10(Lambda_I) = 9.678036` (`< 1e-5` vs Python).
- T5: `chi2_1dof_95 = 3.841458820694126`, `chi2_2dof_95 = 5.991464547107982`.

Dynamic audit (`data/audit_report.json`): **`14` calculated checks (`9` flagged, zero hardcoded booleans)** and **`26` manual-reading entries**, surfacing: internal PDG 2026 rounding (`33.47` vs `33.46 fb`, `AUD-01`), CMS `44/588 = 0.07483 fb` vs ATLAS `0.079 fb` (`AUD-05`), post-PDG CMS `HHH` tightening `190 -> 185` (`AUD-06`), PRL 137 harmonized CMS expected shift `7.19 -> 8.0` (`AUD-07`), HL-LHC Table 2 quadrature reconciliation (`AUD-08`), ATLAS Sec. 6.7 prose `'1% and 5%'` vs Table 23 (`AUD-09`), LO `gg->3h` vs CMS `588x` (`AUD-10`), ATLAS `bbγγ` v2 `3.7` vs PDG v1 `3.8` (`AUD-11`), and CMS `HIG-24-012` citing ATLAS `2411.02040` luminosity as `139` vs `126 fb^-1` (`AUD-14`).
