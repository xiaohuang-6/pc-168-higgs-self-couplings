# PC-168: Trilinear and Quartic Higgs Self-Couplings at the Electroweak Minimum

This repository contains a reproducible, **partial result** for OpenRSI Physics Commons problem **PC-168** (`PC-000168`: *"Trilinear and quartic Higgs self-couplings at the electroweak minimum"*).

The experimental determination of the Higgs trilinear ($\kappa_3 \equiv \kappa_\lambda = \lambda_3 / \lambda_3^{\mathrm{SM}}$) and quartic ($\kappa_4 = \lambda_4 / \lambda_4^{\mathrm{SM}}$) self-couplings — and whether they agree with the Standard Model (SM) values fixed by $(m_H, G_F)$ — remains **strictly open** and requires new collider data. We explicitly separate reproduced benchmarks (SM PDG 2026 couplings, 1D slices of `arXiv:1704.02311` Eq. (29), pure-Goldstone `3G->3G` / `Z_L^4->Z_L^4` from `arXiv:1902.05556v2`, DGMP $\delta Z_H$, Buttazzo 2-loop RGEs) from **new results derived here**:

- **Exact 2D finite-$s$ $hh\to hh$ unitarity region $\mathcal{U}_2$** refuting the independence claim following `arXiv:1704.02311` Eq. (29): $|\kappa_3|_{\max}(\kappa_4)$ grows monotonically from `0` ($\kappa_4 = -64.874$) through `5.5055` ($\kappa_4 = -30$) and `6.4613` ($\kappa_4 = 1$) to **`7.8470`** at $\kappa_4 = +64.874$ (`+21.45%` wider), while Eq. (29) corners $(6.4613, -30)$ and $(6.4613, -60)$ violate $|\mathrm{Re}\,a_0|\le 1/2$ (`0.635`, `0.782`).
- **Complete 20-state $O(4)$ $3\to 3$ and $10\times 35$ $2\to 4$ matrices of $V_6$**: completing Chang & Luty's 10-state pure-Goldstone $3G\to 3G$ (`21/2`, `13.32 TeV`; `arXiv:1902.05556v2` Eq. (2.20)) with the Higgs $h$ raises the max eigenvalue to **`12`** (`{12: 4, 3: 16}`), tightening $E_{\max}$ by $\sqrt{7/8}$ (`-6.46%`) to **`12.461 +/- 0.011 TeV / |dk3|^(1/2)`** (and proving $3\to 3$ strictly dominates $2\to 4$ at `14.818 TeV`).
- **Exact all-orders SMEFT $(V_6 + V_8)$ breakdown scales** ($\tilde{e}_6 = 4\delta\kappa_3 - \frac{1}{2}\delta\kappa_4$, $\tilde{e}_8 = \frac{1}{4}\delta\kappa_4 - \frac{3}{2}\delta\kappa_3$): full 35-state $O(4)$ $4\to 4$ (`{120: 1, 60: 9, 12: 25}`) tightens Chang & Luty's $Z_L^4\to Z_L^4$ (`6.072 TeV`) by $(7/16)^{1/4}$ (`-18.67%`) to **`4.938 TeV / |dk3 - dk4/6|^(1/4)`**, and retaining the $O(v^2)$ 6-point term of $V_8$ in $3\to 3$ bounds CMS `HHH -> 6b` ($\kappa_4 = 185, \kappa_3 = 1$) at **`615.7 GeV`** (`4->4`: `2.098 TeV`) and HL-LHC S3 ($\kappa_4 = 99$) at **`843.6 GeV`** (`4->4`: `2.456 TeV`).
- **Dynamic primary-source audit** (`14` calculated checks, `9` flagged, zero hardcoded booleans; `26` manual-reading entries), including HL-LHC Table 2 reconciliation (`7.613` vs `7.6 sigma`) and `CMS HIG-24-012` citing `ATLAS 2411.02040` as `139` vs `126 fb^-1`.

## Modules

1. **Theorem 1** (`scripts/prove_theorem_1.py`, `data/results_t1.json`): SM conventions, PDG 2026 80-dps Arb couplings, Warsaw/SILH dim-6/dim-8/kinetic mappings, HEFT independence, and pure dim-6 vacuum thresholds ($\kappa_3 = 1, 7/3, 3$).
2. **Theorem 2** (`scripts/prove_theorem_2.py`, `data/results_t2.json`): LET $gg\to HH$ and $gg\to HHH$, finite-$m_t$ $F_\triangle(\tau)$ expansion through $\mathcal{O}(x^4)$ (**`52/1575`** at $x^3$, **`1024/51975`** at $x^4$, err `1.93e-17` at $x=10^{-3}$; Feynman $C_0$ `6.36e-45`), VBF $2\times$ fixed-$\kappa_V$ bias, and coupling-shift degeneracies.
3. **Theorem 3** (`scripts/prove_theorem_3.py`, `data/results_t3.json`): LQT $3\times 3$ benchmark, 1D `hh->hh` slices, **new** exact 2D $\mathcal{U}_2$ envelope, exact all-orders dim-6 `[-5.2486, 7.3424]`, **new** full $O(4)$ $3\to 3$ / $2\to 4$ / $4\to 4$ matrices, and exact all-orders $V_6 + V_8$ cutoffs.
4. **Theorem 4** (`scripts/prove_theorem_4.py`, `data/results_t4.json`): Exact $\delta Z_H$ (`-1.5365e-3` at $125\,\mathrm{GeV}$) **plus** full process-dependent `arXiv:1607.04251` Tables 1–2 $C_1$ shifts at $\kappa_3 = 5$ (`ttH +9.85%`, `ZH +0.99%`, `WH +0.38%`, `ggF -1.03%`, `VBF -1.10%` via Eq. (2.6)), CW shifts (`-9.456%`, `-37.823%`), and 1-/2-loop SM RGEs.
5. **Theorem 5** (`scripts/prove_theorem_5.py`, `data/results_t5.json`): 80-dps $\chi^2$ quantiles, LO $gg\to HHH$ polynomial valley shift, HL-LHC `7.613 sigma` reconciliation, ATLAS `H+HH` profiling shift, and experimental vs unitarity / $V_6+V_8$ cutoff comparison.
6. **Dynamic primary-source audit** (`scripts/audit_literature.py`, `data/audit_report.json`): `14` calc (`9` flagged), `26` manual.
7. **Independent zero-dependency ISO C++17 cross-check** (`scripts/crosscheck.cpp`, `data/results_cpp.json`): Portable ISO C++17 (`std::fabs`, verified warning-free with `g++ -std=c++17 -O2 -Wall -Wextra -Werror`) cross-checking T1–T5 including $F_\triangle$ $x^3$ (`52/1575`), $\mathcal{U}_2$ boundary (`7.8470348`, `5.5054808`), and DGMP Eq. (2.6) (`ttH +9.8453%`, `ZH +0.9944%`).

## Quick Verification

```bash
./verify.sh
```

To recompute all theorems, audit, and C++17 outputs from scratch (deterministic, refuses `python3 -O` and `PYTHONOPTIMIZE=1`):

```bash
python3 -B scripts/check_all.py --recompute --skip-manifest
```

`./verify.sh` verifies committed `data/*.json`, recompiles and compares `scripts/crosscheck.cpp` live, checks **`30/30`** adversarial tamper tests, enforces `PYC_COUNT=0`, and checks every file's SHA-256 against `manifest.json`.

## License

Text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); code in `scripts/` and `verify.sh` is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). See [LICENSE](LICENSE). No third-party PDFs, `.tex` sources, or private data are redistributed.
