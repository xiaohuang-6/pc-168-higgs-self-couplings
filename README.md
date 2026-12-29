# PC-168: Trilinear and Quartic Higgs Self-Couplings at the Electroweak Minimum

This repository contains a reproducible, **partial result** for OpenRSI Physics Commons problem **PC-168** (`PC-000168`: *"Trilinear and quartic Higgs self-couplings at the electroweak minimum"*).

The experimental determination of the Higgs trilinear ($\kappa_3 \equiv \kappa_\lambda = \lambda_3 / \lambda_3^{\mathrm{SM}}$) and quartic ($\kappa_4 = \lambda_4 / \lambda_4^{\mathrm{SM}}$) self-couplings — and whether they agree with the Standard Model (SM) values fixed by $(m_H, G_F)$ — remains **strictly open** and requires new collider data. We explicitly separate **reproduced benchmarks** from **specific extensions added here**:

- **Reproduced and cross-certified benchmarks** (PDG 2026 80-dps Arb + portable ISO C++17 `std::fabs`): SM couplings, SMEFT dim-6/dim-8/kinetic mappings, pure dim-6 vacuum thresholds, LET `gg->HH`/`gg->HHH`, corrected `F_tri` series (`52/1575` at $x^3$, `1024/51975` at $x^4$), DGMP `arXiv:1607.04251v3` $\delta Z_H$ and Table 1–2 shifts at $\kappa_3=5$, Buttazzo 2-loop RGEs, 1D `arXiv:1704.02311` Eq. (29) slices, the **joint 2D $hh\to hh$ unitarity region** (`arXiv:1803.04359` Appendix A & Fig. 7; `arXiv:2312.04646` Eq. (4) & Fig. 1), and Chang & Luty (`arXiv:1902.05556v2` Eq. (2.20), Table 1) + `arXiv:2009.11293` (Secs. 2.1 & 2.3).
- **Specific additions beyond those papers:**
  - **Explicit variational envelope & PDG 2026 tables for the reproduced joint $hh\to hh$ region:** closed-form $\kappa_3^{\max}(\kappa_4)$, exact limit `0` at $-\kappa_4^{\max}$, peak `7.8470` at $+\kappa_4^{\max}$, area ratio `0.9588` vs Eq. (29) rectangle, Eq. (29) corner violations (`0.635`, `0.782`), dim-6 `[-5.2486, 7.3424]`, exact $2\to 2$ violation onset energies at $\kappa_4 = 185$ (`268.04 GeV`) and `99` (`337.16 GeV`), and dual-engine `mpmath` + ISO C++17 checks.
  - **Complete parity-block $O(4)$ contact matrices for the *truncated* $(H^\dagger H)^3$ and $(H^\dagger H)^4$ EFTs (NOT model-independent):** 20-state $3\to 3$ (`{12: 4, 3: 16}`, `12.461 +/- 0.011 TeV / |dk3|^{1/2}`, shifting the crossover to $hh\to hhh$ from `6.05` to `6.92` inside the truncated theory of `arXiv:2009.11293` Sec. 2.3), `10x35` $2\to 4$ (`14.818 +/- 0.013 TeV`), and pure-contact 35-state $(H^\dagger H)^4$ $4\to 4$ (`4.938 +/- 0.002 TeV / |dk3 - dk4/6|^{1/4}`). Revision-1 contact-only $3\to 3$ estimates (`615.7 GeV`, `843.6 GeV`, `3.532 TeV`, `1.564 TeV`) are **withdrawn** because two-quartic-vertex diagrams are omitted and $2\to 2$ `hh->hh` is already non-perturbative (`|a_0| = 1.30`, `0.73`).
  - **Dynamic primary-source audit** (`14` calc / `9` flagged / `28` manual), including HL-LHC Table 2 reconciliation (`7.613` vs `7.6 sigma`) and `CMS HIG-24-012` citing `ATLAS 2411.02040` as `139` vs `126 fb^-1`.

## Modules

1. **Theorem 1** (`scripts/prove_theorem_1.py`, `data/results_t1.json`): SM conventions, PDG 2026 80-dps Arb couplings, Warsaw/SILH dim-6/dim-8/kinetic mappings, HEFT independence, and pure dim-6 vacuum thresholds ($\kappa_3 = 1, 7/3, 3$).
2. **Theorem 2** (`scripts/prove_theorem_2.py`, `data/results_t2.json`): LET $gg\to HH$ and $gg\to HHH$, finite-$m_t$ $F_\triangle(\tau)$ expansion through $\mathcal{O}(x^4)$ (`52/1575` at $x^3$, `1024/51975` at $x^4$, err `1.93e-17` at $x=10^{-3}$; Feynman $C_0$ `6.36e-45`), VBF $2\times$ fixed-$\kappa_V$ bias, and coupling-shift degeneracies.
3. **Theorem 3** (`scripts/prove_theorem_3.py`, `data/results_t3.json`): LQT $3\times 3$ benchmark, 1D `hh->hh` slices, reproduced joint 2D $\mathcal{U}_2$ (`arXiv:1803.04359`, `arXiv:2312.04646`), large-$\kappa_4$ $2\to 2$ violation onsets (`268.04`, `337.16 GeV`), model-independent `3G->3G` (`13.321 TeV`), and truncated $(H^\dagger H)^3$ / pure-contact $(H^\dagger H)^4$ $O(4)$ matrices.
4. **Theorem 4** (`scripts/prove_theorem_4.py`, `data/results_t4.json`): Exact $\delta Z_H$ (`-1.5365e-3` at $125\,\mathrm{GeV}$) plus process-dependent `arXiv:1607.04251` Tables 1–2 $C_1$ shifts at $\kappa_3 = 5$ (`ttH +9.85%`, `ZH +0.99%`, `WH +0.38%`, `ggF -1.03%`, `VBF -1.10%` via Eq. (2.6)), CW shifts (`-9.456%`, `-37.823%`), and 1-/2-loop SM RGEs.
5. **Theorem 5** (`scripts/prove_theorem_5.py`, `data/results_t5.json`): 80-dps $\chi^2$ quantiles, LO $gg\to HHH$ polynomial valley shift, HL-LHC `7.613 sigma` reconciliation, ATLAS `H+HH` profiling shift, and direct $2\to 2$ unitarity-gap comparison.
6. **Dynamic primary-source audit** (`scripts/audit_literature.py`, `data/audit_report.json`): `14` calc (`9` flagged), `28` manual.
7. **Independent zero-dependency ISO C++17 cross-check** (`scripts/crosscheck.cpp`, `data/results_cpp.json`): Portable ISO C++17 (`std::fabs`, warning-free under `g++ -std=c++17 -O2 -Wall -Wextra -Werror`) cross-checking T1–T5 including $F_\triangle$ $x^3$ (`52/1575`), $\mathcal{U}_2$ (`7.8470348`, `5.5054808`), $|a_0^{hh\to hh}|$ at `615.7`/`843.6 GeV` (`1.2972664`, `0.7251720`), and DGMP Eq. (2.6) (`ttH +9.8453%`, `ZH +0.9944%`).

## Quick Verification

```bash
./verify.sh
```

To recompute all theorems, audit, and C++17 outputs from scratch (deterministic, refuses `python3 -O` and `PYTHONOPTIMIZE=1`):

```bash
python3 -B scripts/check_all.py --recompute --skip-manifest
```

`./verify.sh` verifies committed `data/*.json`, recompiles and compares `scripts/crosscheck.cpp` live, checks **`31/31`** adversarial tamper tests, enforces `PYC_COUNT=0`, and checks every file's SHA-256 against `manifest.json`.

## License

Text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); code in `scripts/` and `verify.sh` is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). See [LICENSE](LICENSE). No third-party PDFs, `.tex` sources, or private data are redistributed.
