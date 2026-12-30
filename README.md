# PC-675: Specific-heat exponent discrepancy at the helium-4 lambda transition

Quantitative partial result auditing and extending prior analyses of the STS-52 microgravity $^4\text{He}$ specific-heat deposit (`EPAPS E-PRBMDO-68-041341`, `LPE_Cp_040803.TXT` and `bin_Cp_040803.TXT`) against 3D $O(2)$/XY conformal bootstrap and Monte Carlo predictions.

## What this repository contains

- `proof.md` — full write-up of Theorems 1–5, primary-source audit, caught bugs, and honest scoping.
- `log.md` — chronological research and bug-catch log.
- `scripts/common.py` — strict optimization-flag guard (`-O`/`-OO`/`PYTHONOPTIMIZE` refused with literal `exit 2`), SHA-1-verified EPAPS loader, and exact-component bitmask-DP dual-HRT pairing.
- `scripts/prove_theorem_1.py` — SymPy exact RG thermal-scaling-field expansion **with** Wegner terms (`e_k = 1 + q_1 p_k(p_k+1)/(p_k-1)`, noting common `e` is an assumed fit ansatz), exact `α → 0` limit, universal ratio $R_\alpha$, and 80-dps `python-flint` Arb hyperscaling intervals.
- `scripts/prove_theorem_2.py` — SymPy exact dual-HRT Jacobian, common-mode $\lambda$ non-identifiability proof, exact $T$-argument correction, exact $2\times 2$ correlated-pair MLE $\hat{r}_{\mathrm{MLE}} = (S_u - S_v)/(S_u + S_v)$ with Fisher variance $(1-r^2)^2/N_p$, and Schur-complement $\mathrm{VIF}(\alpha)$.
- `scripts/prove_theorem_3.py` — Raw EPAPS forensics: exact-component pairing, quartet `(173,174,175,176)` / 0-based `#12650` match confirmation, multi-regime `T`-column regressions (including above-$T_\lambda$ `P1(+)`/`P2(+u)` continuation and Segment-2 check), `σ_n/σ_q` telemetry observations, zero-parameter $\mathrm{Var}(v)$ reductions, and 80-dps Arb normal-equation check.
- `scripts/prove_theorem_4.py` — Full unbiased `M0`/`M1` refit matrix across $\lambda \in [0, 1]$, symmetric 4-track fixed & empirical-Bayes hierarchical random-effects offsets, selection-adjusted Track-C audit (Šidák-4), leave-one-track-out, `DROP (-13 μK, -92 nK]`, above-$T_\lambda$ `S2` + $T$-argument correction, `#9822` rev-2 `a_c^-`/`c_1` check, free-$\alpha$ `M1` extrapolation across `-13 μK`, bimodal-safe 1D profile-integrated Bayes factors $\ln B$, and 80-dps Arb `M1` normal-equation certification.
- `scripts/prove_theorem_5.py` — Exact Bayes-rule evidence-weighted archival mixture posterior over $\lambda \in \{0, 1\}$ (unscaled and Birge-scaled CB2020/MC), prior-width Bayes-factor scaling, 80-dps Arb Josephson hyperscaling check ($3\zeta+\alpha-2=0$), and `L`-knowledge power budget.
- `scripts/audit_literature.py` — Dynamic `checked_by_calculation` audit (zero hardcoded booleans) vs `manual_reading_only`.
- `scripts/tamper_tests.py` — 37 adversarial tamper tests.
- `scripts/check_md_hygiene.py` — Balanced `$`/`$$`, header, and leak-hygiene validator.
- `src/cpp_crosscheck.cpp` — Zero-dependency ISO C++17 independent cross-check (`-std=c++17 -O2 -Wall -Wextra -Werror`), including embedded FIPS 180-4 SHA-1, exact-component pairing, QR `M0`/`M1` solvers, and 200-trial deterministic Monte Carlo injection-recovery.
- `verify.sh` — Single-command end-to-end verification and hygiene gate.
- `manifest.json` — SHA-256 manifest of all repository files.
- `trace/events.jsonl` — Redacted `pc-trace/1` provenance log.

## External data (not redistributed)

No third-party PDFs, `.tex` sources, or official EPAPS data files are redistributed in this repository. To run `./verify.sh`, obtain `codedata.zip` from D. Z. Liu's CC BY 4.0 Zenodo archive:

```bash
curl -sSL -o codedata.zip "https://zenodo.org/api/records/24050416/files/codedata.zip/content"
unzip codedata.zip "data/epaps_raw/*"
export PC675_DATA_DIR="$PWD/data/epaps_raw"
./verify.sh
```

`common.py` and `src/cpp_crosscheck.cpp` verify exact SHA-1 digests:
- `LPE_Cp_040803.TXT`: `291cdb300dd08155a364b25d9b51dc1dd5fdece0`
- `bin_Cp_040803.TXT`: `76104d0bf1a1c50af8931e212de47631599ce63e`

## License

Code is released under Apache-2.0; text and derived JSON outputs are released under CC BY 4.0.
