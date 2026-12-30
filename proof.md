# PC-675: Partial Result — Certified RG Degeneracy, Multi-Regime Thermometry Audit, Archival Attribution Bounds, and Selection-Corrected Refits of the STS-52 $^4\text{He}$ Specific-Heat Data

## Scope and Honest Status

This work delivers a quantitative, falsifiable **partial result** toward **PC-675** (*Specific-heat exponent discrepancy at the helium-4 lambda transition*). We explicitly do **not** claim to resolve the full theory–experiment discrepancy unconditionally. Across the full archived STS-52 microgravity flight table (`EPAPS E-PRBMDO-68-041341`, `LPE_Cp_040803.TXT`, $N = 1{,}720$ in $5\times 10^{-10} < |t| < 10^{-2}$, SHA-1 `291cdb300dd08155a364b25d9b51dc1dd5fdece0`), we prove that **two distinct archival unknowns** prevent an unconditional closure without original STS-52 flight logs (thermometer IDs, timestamps, and heater powers):

1. **Sensor-attribution ambiguity ($\lambda \in \{0, 1\}$):** Lipa et al. (2003, Secs. IV.A & IV.C) document that only one of the two calorimeter paramagnetic-salt High Resolution Thermometers (HRTs) was nulled and second-order cross-calibrated at $-13\,\mu\text{K}$, but `LPE_Cp_040803.TXT` omits sensor IDs. Neither differential pair observables, free-$\alpha$ goodness of fit, nor free-$\alpha$ `M1` extrapolation from $T \le -13\,\mu\text{K}$ uniquely identifies whether the noisier ($\lambda = 1$) or quieter ($\lambda = 0$) reading belongs to that sensor. Under an equal-prior Bayes-rule evidence-weighted mixture $P(\lambda=0)=P(\lambda=1)=1/2$ (unscaled likelihood), **`47.4%` (`4-track-fixed`) to `60.1%` (`no-offset`) of the total posterior variance on $\alpha$ is pure archival $\lambda$ ambiguity** (`40.3%–63.5%` under Birge-scaled fixed-$s_B(\lambda)$ variance, noting the omitted $-N\ln s_B(\lambda)$ normalization caveat in Theorem 5).
2. **Track-C run-offset selection:** Treating all four reconstructed heating sweeps (`A–D`) symmetrically yields $Z_{\text{CB}} = 2.27\sigma$ ($\lambda=1$) to $4.28\sigma$ ($\lambda=0$), whereas isolating a free offset on Track C alone is a post-selection choice that lowers $\lambda=1$ to $0.71\sigma$ (`0.51σ` vs Hasenbusch 2025 MC) while leaving $\lambda=0$ at $4.42\sigma$.

All third-party PDFs, LaTeX sources, and EPAPS data files remain external to this repository and are verified strictly by SHA-1 digest.

## Prior Work Built Upon

- **Lipa, Nissen, Stricker, Swanson, and Chui (2003)**, *Phys. Rev. B* **68**, 174518 (`arXiv:cond-mat/0310163v1`) and EPAPS `E-PRBMDO-68-041341`: primary STS-52 flight dataset and Eq. (9) baseline `M0` ($\alpha = -0.01264(24)$ Table II; $-0.0127(3)$ abstract).
- **Campostrini, Hasenbusch, Pelissetto, and Vicari (2006)** (`arXiv:cond-mat/0605083v1`), **Hasenbusch (2006)** (`arXiv:cond-mat/0607189v1`, $R_\alpha = 4.01(5)$), **Hasenbusch (2019)** (`arXiv:1910.05916v2`), **Chester et al. (2020)** (`arXiv:1912.03324v2`, Eq. (41) $\Delta_s = 1.51136(22)$), **Rychkov and Su (2024)** (`arXiv:2311.15844v3`), **Hasenbusch (2025)** (`arXiv:2507.19265v1`, $y_t = 1.48872(5)$), **Rychkov (2026)** (`arXiv:2509.02779v3`), **Dohm (1998)** (`arXiv:cond-mat/9803095v2`), and **Poluektov (2023)** (`arXiv:2306.13439v1`).
- **Zongmin Liu / Dylan Z. Liu (2026)**, Zenodo records `23440122` (*Zongmin Liu*, `created: 2026-10-17`, metadata `pub_date: 2024-09-17`) and `24050416` (*Dylan Z. Liu*, `created: 2026-11-08`, metadata `pub_date: 2025-01-08`): pioneered the RG-complete `M1` refit on `LPE_Cp_040803.TXT` ($11.0\sigma \to 4.6\sigma$ LS, $4.9\sigma$ MAP natural priors, $6.2\sigma$ at $L\sim\mathcal{N}(0, 50^2)$), and localized half of `M1`'s tension to the 36 points in $10^{-7}\le |t| < 10^{-6}$ ($T < T_\lambda$).
- **Physics Commons Issue `#9822` (Dec 2026)** and its two rounds of review: reconstructed 190 EPS figure points, exposed the internal pairing split in $[10^{-7}, 10^{-6})$, withdrew the earlier $13\,\mu\text{K}$/$1.28\sigma$ headline, and triggered the `c_1 t` / `a_c^-` sensitivity audit.
- **Physics Commons Issue `#12650` (Dec 2026)** and its revision-1 review: discovered the $-0.09051\%$ `T`-column calibration slope (`S2`), four interleaved sweeps (`A–D`), the Track-C offset (`S3`), the scale-dependent correlation $r_{\text{MLE}}(t)$ (`S1`), and the double-well $(e<0, e>0)$ posterior. Its review flagged two overclaims that our work directly addresses: (1) claiming full resolution at $\lambda = 1$ without independent sensor identification, and (2) singling out Track C post-hoc without symmetric or selection-adjusted reporting.

### New Contributions Beyond Prior Work

1. **Exact SymPy term-by-term RG expansion, $\alpha \to 0$ limit, and assumed common-$e$ ansatz (Theorem 1):** Deriving $C_p = -(1+t)\partial^2 f_s/\partial t^2$ **with** Wegner terms $f_{s,k}(u_t) = -\frac{A_{k-}}{\alpha_k(\alpha_k-1)(\alpha_k-2)}|u_t|^{p_k}$ ($p_k = 2 - \alpha + k\Delta$, $k=0,1,2$) proves $e_{k,-} \equiv e_{k,+} = 1 + q_1 p_k(p_k+1)/(p_k-1)$ identically, which **differs across orders** when $q_1 \ne 0$ ($c_0 = 5.9852$, $c_1 = 5.8403$ [`-2.42%`], $c_2 = 6.0430$ [`+0.97%`] at CB2020). Taking $\alpha \to 0$ cancels all $1/\alpha$ poles while retaining $-A_- e_0 t \ln|t|$, the $T>0$ jump $-A_- R_\alpha e_0 t$, and distinct Wegner cross terms $A_{1-} x^\Delta(1 - e_1 x) + A_{2-} x^{2\Delta}(1 - e_2 x)$. Thus a single common $e$ multiplying $(1 + a_\pm|t|^\Delta + b_\pm|t|^{2\Delta})$ in the `M1` fit form is explicitly an **assumed fit ansatz** (exact at $q_1 = 0$ and within $\sim 2.4\%$ across $k=0,1,2$ near 3D $O(2)$ exponents). Also provides 80-dps `python-flint` Arb intervals from printed PDFs (catching the $-0.015262$ vs rounded $-0.01525$ difference and interval-arithmetic nonlinear centering of $4.55\times 10^{-8}$).
2. **Exact dual-HRT Jacobian, $\lambda$ non-identifiability, and $2\times 2$ MLE Fisher variance (Theorem 2):** Proves $(C_{p,n}-C_{p,q})/C_{p,q} = (\delta_n - \delta_q)/(1-\delta_n) = \delta + \lambda\delta^2 + O(\delta^3)$, common-mode invariance of differential observables, exact $T$-argument correction ratio $-A|t|^{-\alpha}/C_p \approx -5.11\%$ at $-1\,\mu\text{K}$, exact MLE $\hat{r}_{\mathrm{MLE}} = (S_u - S_v)/(S_u + S_v)$ with $\mathrm{Var}(\hat{r}_{\mathrm{MLE}}) = (1-r^2)^2/N_p$, and Schur-complement $\mathrm{VIF}(\alpha) = (1-\rho_{\alpha L}^2)^{-1}$.
3. **New raw-EPAPS discoveries & confirmation of `#12650` indices/telemetry (Theorem 3):**
   - **Above-$T_\lambda$ continuation of `S2`:** Quantifies that the $+0.095\%$ slope persists across $T_\lambda$ into the normal phase (`P1(+)` $+0.159\pm 0.062\%$, `P2(+u)` $+0.102\pm 0.034\%$). Adding those 12 $T>0$ pairs to `Seg3+B+C+D` (42 pairs total) keeps $(c_0, c_1) = (+0.09496\%, +0.01088\%/\mu\text{K})$ unchanged to 4 digits while cutting residual RMS from $105.1\text{ pK}$ to **`91.0 pK`** ($-13.4\%$).
   - **Telemetry observation on Track D (withdrawing earlier false correction to `#12650`):** Confirming `#12650`, Track C ($\sigma_n/\sigma_q \in [1.200, 1.290]$) is strictly disjoint from Tracks A and B (`[1.079, 1.150]`, Mann–Whitney $p = 4.91\times 10^{-5}$). `#12650` stated disjointness against **Tracks A and B only** (not Track D), so our earlier claim of refuting `#12650` is **withdrawn**. As an independent empirical observation, Track D's first 4 pairs also show elevated $\sigma_n/\sigma_q \in [1.254, 1.312]$, before dropping to `[1.054, 1.120]` on its last 6 pairs.
   - **Quartet `(173, 174, 175, 176)` & indexing confirmation (withdrawing earlier typo claim against `#12650`):** In **1-based** EPAPS data-row numbering, Track C contains `[173, 175]` ($\Delta T = -1.670\text{ nK}$, $\sigma_n/\sigma_q = 1.264$), Track A contains `[174, 176]` ($-5.502\text{ nK}$, $1.113$), row `172` belongs to Track D (`[171, 172]`), the 3 excluded rows are `1346–1348`, and the singleton nulling marker is `120`. In **0-based** indexing (used consistently by `#12650`), all five Track-C pairs `[(142,143),(148,149),(154,155),(172,174),(186,187)]`, excluded rows `1345–1347`, and singleton `119` match exactly — our earlier "typo" claim is **withdrawn**.
   - **Segment-2 check & Track-C curvature drift:** Segment 2 ($T > -400\,\mu\text{K}$) exhibits $-d(T_n-T_q)/dT = +0.00349\%$ ($+34.9\text{ ppm}$), with weighted mean $\Delta C_p/C_p = +17.9 \pm 26.3\text{ ppm}$ (`6/9` wide-step pairs negative) and negligible shift on $\alpha$ ($<0.07\sigma$). Adding quadratic curvature $c_1$ across `Seg3+A+B+C+D` collapses Track C's apparent linear `drift_k` from $+0.107$ to $+0.028\pm 0.045\text{ nK/pulse}$ (indistinguishable from Track B $+0.017$ and Track D $-0.005$).
4. **Full unbiased refit matrix, archival-mixture posterior, and 80-dps `M1` certification (Theorems 4–5):** Reports the complete $\lambda \in \{0, 0.25, 0.5, 0.75, 1.0\}$ × `{no-offset, 4-track-fixed, EB random-effects, Track-C post-selection}` matrix, all four leave-one-track-out fits, `DROP (-13 μK, -92 nK]` (zero `S2`/Track-C assumptions), exact Šidák-4 look-elsewhere adjustment, free-$\alpha$ `M1` extrapolation across $-13\,\mu\text{K}$ (proving neither $\lambda=0$ nor $\lambda=1$ is separated independently of $\alpha_{\text{CB}}$), `#9822` rev-2 `a_c^-`/`c_1` check (both $\alpha$-free and $\alpha_{\text{CB}}$-fixed), and **80-dps `python-flint` Arb** inversion of the `M1` normal equations ($\kappa_{\text{raw}} = 6.06\times 10^{21}$, $\kappa_{\text{norm}} = 5.24\times 10^{10}$, matching IEEE column-normalized $\sigma(\alpha)$ to $3.57\times 10^{-6}$ relative accuracy).
5. **Zero-dependency ISO C++17 cross-check (`src/cpp_crosscheck.cpp`)**: Embedded FIPS 180-4 SHA-1, exact-component bitmask-DP pairing, QR `M0`/`M1` solvers, and 200-trial deterministic Monte Carlo verification of $\hat{r}_{\mathrm{MLE}}$ and `M0`/`M1`.

---

## Theorem 1 — Exact RG Scaling-Field Expansion, $\alpha \to 0$ Limit, and Hyperscaling Intervals

From the singular free energy including Wegner correction-to-scaling terms, $f_s(u_t) = -\sum_{k=0}^{2}\frac{A_{k-}}{\alpha_k(\alpha_k-1)(\alpha_k-2)}|u_t|^{p_k}$ with $p_k = 2 - \alpha + k\Delta$ ($\alpha_k = \alpha - k\Delta$) and analytic thermal scaling field $u_t = t + q_1 t^2 + q_2 t^3$, applying $C_p = -(1+t)\partial^2 f_s/\partial t^2$ (`scripts/prove_theorem_1.py`, `data/results_t1.json`) yields **term-by-term** linear coefficients identical on both sides of $T_\lambda$:

$$e_{k,-} \equiv e_{k,+} = 1 + q_1\frac{p_k(p_k+1)}{p_k-1}, \qquad p_k = 2 - \alpha + k\Delta \quad (k = 0, 1, 2).$$

SymPy proves identically that $e_1 - e_0 \ne 0$ and $e_2 - e_0 \ne 0$ whenever $q_1 \ne 0$ (and $e_0 = e_1 = e_2 = 1$ iff $q_1 = 0$). At CB2020 ($\alpha = -0.015262$, $\Delta = 0.5334$), 80-dps `python-flint` Arb evaluates $c_k = (e_k - 1)/q_1$ as $c_0 = [5.9852 \pm 0.0032]$, $c_1 = [5.8403 \pm 0.0444]$ (`-2.42%` vs $c_0$, lying near the minimum $3+2\sqrt{2}\approx 5.8284$ at $p = 1+\sqrt{2}$), and $c_2 = [6.0430 \pm 0.0712]$ (`+0.97%` vs $c_0$). Therefore, writing a single shared factor $(1 + e t)$ outside $(1 + a_\pm |t|^\Delta + b_\pm |t|^{2\Delta})$ (as in Liu's `M1` fit form) is an **assumed fit ansatz**, not an exact RG identity for general $q_1 \ne 0$.

Setting $B = -A_-/\alpha + B_0$, $A_+ = A_-(1 - \alpha R_\alpha)$, and $E = L - e_0 A_-/\alpha$ (with $A_{1-}, A_{2-}$ kept finite), SymPy takes the exact limit $\alpha \to 0$ and confirms cancellation of every $1/\alpha$ pole while retaining finite non-trivial terms with distinct $(e_0, e_1, e_2)$:

$$C_p^-(x) \to -A_-\ln x + A_- e_0 x\ln x + B_0 - L x + A_{1-} x^\Delta(1 - e_1 x) + A_{2-} x^{2\Delta}(1 - e_2 x), \qquad x = -t > 0,$$
$$C_p^+(x) \to -A_-\ln x - A_- e_0 x\ln x - A_- R_\alpha(1 + e_0 x) + B_0 + L x, \qquad x = +t > 0.$$

Thus all three near-linear terms have exponents $\{1,\; 1-\alpha = 1.01526,\; 2\Delta - \alpha = 1.08201\}$ (at CB2020 $\Delta = 0.5334$), spanning only $0.082$ in exponent.

Using 80-dps `python-flint` Arb balls directly from the visually inspected primary PDFs:

| Source (printed PDF value) | $\nu$ (80-dps Arb ball) | $\alpha = 2 - 3\nu$ (80-dps Arb ball) | Lipa Table II $Z$ (fixed th / incl. th) |
|---|---|---|---|
| Chester et al. 2020 Eq. (41), $\Delta_s = 1.51136(22)$ | `[0.6717540999 +/- 9.93e-5]` | `[-0.01526229829 +/- 2.98e-4]` | `10.93σ` / `6.86σ` |
| Chester et al. 2020 Eq. (38), $\Delta_s = 1.51136(18^*)$ | `[0.6717540948 +/- 8.13e-5]` | `[-0.01526228338 +/- 2.44e-4]` | — |
| Hasenbusch 2025 Abstract, $y_t = 1.48872(5)$ | `[0.6717179869 +/- 2.26e-5]` | `[-0.01515396126 +/- 6.77e-5]` | `10.47σ` / `10.08σ` |
| Hasenbusch 2019 Abstract, $\nu = 0.67169(7)$ | `[0.6716900000 +/- 7.01e-5]` | `[-0.01507000000 +/- 2.11e-4]` | — |
| CHPV 2006 Eqs. (3)–(4), $\nu = 0.6717(1)$ | `[0.6717000000 +/- 1.01e-4]` | `[-0.01510000000 +/- 3.01e-4]` | — |

Hasenbusch (2006) $R_\alpha = 4.01(5)$ implies $A^+/A^- = 1.0612(20)$ at CB2020 and $1.0608(10)$ at H2025. Notice also Lipa Abstract $\alpha = -0.0127(3)$ vs CB2020 gives $8.54\sigma$ (fixed theory), matching the literature "8$\sigma$" phrasing.

---

## Theorem 2 — Dual-HRT Measurement Jacobian, Non-Identifiability, and Correlated-Pair MLE

For simultaneous readings $(q, n)$ with temperature maps $T_k(T) = (1 - \delta_k)T + \varepsilon_k$ (`scripts/prove_theorem_2.py`, `data/results_t2.json`), SymPy proves:

1. **Differential identity & common-mode nullspace:** $\mathrm{d}(T_n - T_q)/\mathrm{d}T = -(\delta_n - \delta_q)$ and $(C_{p,n}-C_{p,q})/C_{p,q} = (\delta_n - \delta_q)/(1 - \delta_n)$. Writing $\delta_n = \lambda\delta$, $\delta_q = -(1-\lambda)\delta$ yields $\delta + \lambda\delta^2 + O(\delta^3)$. Both $\mathrm{d}(T_n-T_q)/\mathrm{d}T$ and the leading $C_p$ difference are **strictly invariant** under $(\delta_n, \delta_q) \mapsto (\delta_n + c, \delta_q + c)$, placing $\lambda$ in the exact nullspace of differential pair observables.
2. **Exact $T$-argument correction:** Correcting both step size and midpoint temperature shifts $C_k - C_{\mathrm{mod}}(T_k)$ by $\delta_k(C_{\mathrm{mod}} - A|t|^{-\alpha}) + O(\delta_k^2)$; at $-1\,\mu\text{K}$ ($\alpha = -0.01526$, $A_- = 5.65$, $C_p = 88.5$), the $T$-argument term is $-5.11\%$ of the step-size correction (80-dps Arb: `[-0.051096372 +/- 1.64e-10]`).
3. **Correlated-pair MLE & Fisher variance:** Under $\Sigma = \sigma^2 \begin{pmatrix}1 & r \\ r & 1\end{pmatrix}$ and rotation $u = (z_q+z_n)/\sqrt{2}$, $v = (z_q-z_n)/\sqrt{2}$, Cholesky whitening $w_n = (z_n - r z_q)/\sqrt{1-r^2}$ equals the exact quadratic form, the profile MLE is $\hat{r}_{\mathrm{MLE}} = (S_u - S_v)/(S_u + S_v)$, and the exact $2\times 2$ Fisher inverse gives $\mathrm{Var}(\hat{r}_{\mathrm{MLE}}) = (1-r^2)^2 / N_p$.
4. **Schur-complement collinearity:** $\mathrm{VIF}(\alpha) = (1 - \rho_{\alpha L}^2)^{-1}$.

---

## Theorem 3 — Raw STS-52 EPAPS Forensics & Confirmation of `#12650` Indices

Across `1,723` total rows (`1,720` in $5\times 10^{-10} < |t| < 10^{-2}$; excluded 1-based data rows `1346–1348` [= 0-based `1345–1347`]; singleton nulling marker 1-based row `120` [= 0-based `119`] at $-11.539012\,\mu\text{K}$), exact-component bitmask-DP pairing yields `819` pairs and `82` singletons (`scripts/prove_theorem_3.py`, `data/results_t3.json`), verified identically by zero-dependency ISO C++17.

- **Quartet `(173, 174, 175, 176)` & indexing confirmation (1-based vs 0-based):** Track C pair is 1-based `[173, 175]` = 0-based `[172, 174]` ($T_n - T_q = -1.670\text{ nK}$, $\sigma_n/\sigma_q = 1.264$), and Track A pair is 1-based `[174, 176]` = 0-based `[173, 175]` ($-5.502\text{ nK}$, $1.113$). All five Track-C pairs in 0-based indexing (`[142,143], [148,149], [154,155], [172,174], [186,187]`) match `#12650` identically; our earlier "typo" claim is withdrawn. (1-based row `172` belongs to Track D `[171, 172]`.)
- **Multi-regime `T`-column calibration regressions (zero parameters fitted to $C_p$):**
  - `B+C+D` linear ($24$ pairs): $\delta = +0.09055\% \pm 0.00179\%$ ($-50.6\sigma$, RMS $= 30.5\text{ pK}$); rejects pulse-index drift by $\Delta\mathrm{BIC}(T\text{ vs }k) = -80.7$ ($F(k|T)=2.05$, $p=0.169$). This exceeds Lipa et al.'s claimed $0.0075\%$ Segment-3 bound by **`12.1×`** (`AUD-03`).
  - `Seg3+B+C+D` quadratic ($30$ pairs): $\delta(T) = (+0.09488 \pm 0.00673)\% + (+0.01087 \pm 0.00107)\%/\mu\text{K}\cdot T$ (RMS $= 105.1\text{ pK}$; 80-dps Arb matches IEEE to $<10^{-12}$). Excluding Track C (`25` pairs) gives `(+0.09496 ± 0.00762)% + (+0.01088 ± 0.00121)%/μK · T`.
  - **Extended `Seg3+B+C+D+P1(+)+P2(+u)` ($42$ pairs, crossing $T_\lambda$ to $+0.330\,\mu\text{K}$):** $\delta(T) = (+0.09496 \pm 0.00576)\% + (+0.01088 \pm 0.00092)\%/\mu\text{K}\cdot T$, **RMS $= 91.0\text{ pK}$** ($-13.4\%$, `AUD-11`). Individually, `P1(+)` gives $+0.159\% \pm 0.062\%$ and unswapped `P2(+u)` gives $+0.102\% \pm 0.034\%$.
  - **Zero-parameter $\mathrm{Var}(v)$ reduction on $C_p$:** Across Tracks `A+B+C+D`, $\mathrm{Var}(v)$ drops from `0.968` to `0.266` (**`3.64×`**); on `Seg3`, from `0.797` to `0.635` (`1.25×`).
  - **Curvature resolves Track-C linear drift:** In joint `Seg3+A+B+C+D` (`quad + k`), Track C's `drift_k` falls from $+0.107\text{ nK/pulse}$ (linear-only) to $+0.028\pm 0.045\text{ nK/pulse}$, matching Track B ($+0.017$) and Track D ($-0.005$); only Track A retains strong post-nulling drift ($+0.387\text{ nK/pulse}$).
- **Telemetry observation (`AUD-10`, earlier correction to `#12650` withdrawn):** Confirming `#12650`, Track C's $\sigma_n/\sigma_q \in [1.200, 1.290]$ (recomputed max `1.290` vs `#12650`'s `1.286`, `0.31%`) is strictly disjoint from Tracks A and B (`[1.079, 1.150]`, Mann–Whitney $p = 4.91\times 10^{-5}$). Because `#12650` claimed disjointness against Tracks A and B only (not Track D), our earlier refutation claim is withdrawn. As an independent empirical note, Track D's first 4 pairs also sit at `[1.254, 1.312]` before dropping to `[1.054, 1.120]` on its last 6 pairs.
- **Segment-2 check:** Across $T \in (-400, -13]\,\mu\text{K}$, $-d(T_n-T_q)/dT = +0.00349\%$ ($+34.9\text{ ppm}$); across all 22 pairs, weighted mean $\Delta C_p/C_p = +17.9 \pm 26.3\text{ ppm}$ (`6/9` wide-step pairs negative).

---

## Theorem 4 — Unbiased Refit Matrix, Selection-Adjusted & Hierarchical Offsets, and 80-dps Conditioning Proof

All fits in `scripts/prove_theorem_4.py` (`data/results_t4.json`) use complex-step Jacobians, column-normalized normal-equation inversion, dual-branch $(e<0, e>0)$ seeding, and `80-dps` Arb verification. At the Liu `M1` LS optimum, the raw Hessian has $\kappa(J^\top J) = 6.06\times 10^{21}$ (normalized $\kappa = 5.24\times 10^{10}$); column-normalized IEEE $\sigma(\alpha) = 0.000757767$ matches 80-dps Arb $0.000757770$ to **`3.57e-6` relative accuracy**.

### Unbiased Model Comparison (CB2020 $\alpha_{\text{CB}} = -0.015262$, H2025 $\alpha_{\text{MC}} = -0.015154$)

| Model / Treatment | $\hat{\alpha}$ | $Z_{\text{CB}}$ | $Z_{\text{MC}}$ | $P = R_\alpha$ |
|---|---|---|---|---|
| `M0` Lipa (`r=0`, $\Delta=0.529$) | `-0.01263(24)` | `11.06σ` | `10.61σ` | `4.149` |
| `M1` Liu LS (`r=0`) | `-0.01178(76)` | `4.69σ` | `4.55σ` | `4.155` |
| `M1` Liu MAP nat (`r=0`) | `-0.01182(67)` | `4.96σ` | `4.76σ` | `4.062` |
| `M1` Liu MAP `L~50` (`r=0`) | `-0.01294(43)` | `5.84σ` | `5.55σ` | `4.069` |
| `S1` only (`r_raw`, MAP nat) | `-0.01165(76)` | `4.42σ` | `4.25σ` | `4.082` |
| `DROP (-13 μK, -92 nK]` (`r_raw`, MAP nat) | `-0.00925(184)` | `3.07σ` | `3.01σ` | `4.073` |
| `DROP (-13 μK, -92 nK]` (`r_raw`, polefree) | `-0.01269(122)` | `2.28σ` | `2.18σ` | `4.154` |
| `DROP (-13 μK, 0)` (`r_raw`, MAP nat) | `-0.00961(256)` | `1.76σ` | `1.73σ` | `4.065` |
| `S1+S2(λ=0.00,+P+T)` no-off / 4-track / `dT_C*` | `-0.01050` / `-0.00983` / `-0.01130` | `5.75σ` / `4.28σ` / `4.42σ` | `5.59σ` / `4.18σ` / `4.27σ` | `4.053–4.061` |
| `S1+S2(λ=0.25,+P+T)` no-off / 4-track / `dT_C*` | `-0.01110` / `-0.01041` / `-0.01186` | `4.92σ` / `3.77σ` / `3.61σ` | `4.76σ` / `3.67σ` / `3.45σ` | `4.058–4.067` |
| `S1+S2(λ=0.50,+P+T)` no-off / 4-track / `dT_C*` | `-0.01168` / `-0.01095` / `-0.01239` | `4.07σ` / `3.27σ` / `2.77σ` | `3.92σ` / `3.17σ` / `2.62σ` | `4.064–4.073` |
| `S1+S2(λ=0.75,+P+T)` no-off / 4-track / `dT_C*` | `-0.01223` / `-0.01146` / `-0.01291` | `3.22σ` / `2.77σ` / `1.87σ` | `3.07σ` / `2.68σ` / `1.72σ` | `4.070–4.079` |
| `S1+S2(λ=1.00,+P+T)` no-off / 4-track / `dT_C*` | `-0.01277` / `-0.01195` / `-0.01340` | `2.34σ` / `2.27σ` / `0.71σ` | `2.20σ` / `2.19σ` / `0.51σ` | `4.075–4.084` |
| `S1+S2(λ=1.00,+P+T,+Seg2)` no-off / 4-track | `-0.01277` / `-0.01191` | `2.27σ` / `2.24σ` | `2.12σ` / `2.16σ` | `4.075–4.080` |
| `S1+S2(λ=1.00,+P+T)` polefree: no-off / 4-track / `dT_C*` | `-0.01412` / `-0.01400` / `-0.01469` | `1.96σ` / `1.59σ` / `0.95σ` | `1.77σ` / `1.46σ` / `0.77σ` | `4.160–4.163` |
| `S1+S2(λ=1.00,+P+T)` `+ω₂, L~50`: no-off / 4-track / `dT_C*` | `-0.01413` / `-0.01406` / `-0.01472` | `2.01σ` / `1.53σ` / `0.93σ` | `1.82σ` / `1.39σ` / `0.74σ` | `4.088–4.092` |

(`*` `dT_C` alone is explicitly a **post-selection** specification shown alongside symmetric 4-track and no-offset fits with no preferred value.)

- **Leave-one-track-out at $\lambda = 1.0$ (`+P+T`, MAP nat):** `drop-A`: `2.67σ`, `drop-B`: `2.91σ`, `drop-C`: `0.28σ` (`0.00σ` MC), `drop-D`: `2.28σ`.
- **Calibration $\pm 1\sigma$ propagation ($\lambda = 1.0$, `+P+T`):** 4-track `[2.24, 2.29]σ`; no-off `[2.27, 2.41]σ`.
- **Hierarchical Empirical-Bayes random effects ($\delta T_g \sim \mathcal{N}(0, \tau^2)$) & Šidák-4 look-elsewhere:**
  - $\lambda = 0.0$: Track C is largest ($-20.0\pm 3.8\text{ nK}$, $Z_{\text{raw}}=5.27\sigma$, $Z_{\text{Šidák-4}}=5.01\sigma$); EB optimal $\tau=8\text{ nK}$ gives $Z_{\text{CB}}=4.60\sigma$ ($\alpha = -0.01003(111)$).
  - $\lambda = 0.5$: Track C ($-17.2\pm 3.8\text{ nK}$, $Z_{\text{raw}}=4.50\sigma$, $Z_{\text{Šidák-4}}=4.20\sigma$); EB optimal $\tau=8\text{ nK}$ gives $Z_{\text{CB}}=3.45\sigma$ ($\alpha = -0.01116(106)$).
  - $\lambda = 1.0$: Track C ($-14.4\pm 3.9\text{ nK}$, $Z_{\text{raw}}=3.72\sigma$, $Z_{\text{Šidák-4}}=3.35\sigma$); EB optimal $\tau=8\text{ nK}$ gives $Z_{\text{CB}}=2.29\sigma$ ($\alpha = -0.01218(101)$; Tracks A, B, D are all $<0.6\sigma$).
- **Free-$\alpha$ `M1` extrapolation from $T \le -13\,\mu\text{K}$ (no $\alpha_{\text{CB}}$ input):** Training on `DROP (-13 μK, -92 nK]` yields $\alpha = -0.00925\pm 0.00184$, which lies $-0.33\%$ below `A+B` HRT-q (`λ=1`, $\chi^2=102.8$) and $-0.14\%$ below `A+B` HRT-n (`λ=0`, $\chi^2=19.5$). Neither sensor matches smoothly, demonstrating that free-$\alpha$ extrapolation from `T <= -13 μK` does **not** identify which HRT was nulled at $-13\,\mu\text{K}$.
- **`#9822` rev-2 `a_c^-` / `c_1 t` check (`|t| >= 1e-6`, `142` points):** With `c_1 = 0` at $\alpha_{\text{CB}}$, $a_c^- = -0.03295(60)$ and $-0.025$ costs $\Delta\chi^2 = 357.8$. With `c_1` free at $\alpha_{\text{CB}}$ fixed, $\Delta\chi^2 = 156.1$. Allowing **both** `c_1` and $\alpha$ free shifts $\alpha$ from $-0.0151$ to $-0.0134$ and lowers the cost of $-0.025$ to **`Δχ² = 3.85`**, directly explaining `#9822` rev-2's observation.

---

## Theorem 5 — Archival-Ambiguity Mixture Posterior, Josephson Check, and Power Budget

1. **Equal-prior Bayes-rule mixture $P(\lambda=0) = P(\lambda=1) = 1/2$ (`scripts/prove_theorem_5.py`, `data/results_t5.json`):** Under Bayes' rule, posterior weights under the free-$\alpha$ model are $w_\lambda^{\text{free}} = Z_{\text{free}}(\lambda)/\sum_{\lambda'} Z_{\text{free}}(\lambda')$ (not fixed `0.5/0.5`), and the mixture Bayes factor is the ratio of summed evidences $B_{\text{mix}} = (Z_{\text{th}}(0)+Z_{\text{th}}(1))/(Z_{\text{free}}(0)+Z_{\text{free}}(1))$ (not the mean of the two ratios):

   | Specification | Scaling | $(w_0^{\text{free}},\, w_1^{\text{free}})$ | $\bar{\alpha} \pm \sigma_{\text{tot}}$ | $f_{\text{arch}}$ | $\ln B_{\text{CB}}^{\text{mix}}$ | $\ln B_{\text{MC}}^{\text{mix}}$ |
   |---|---|---|---|---|---|---|
   | `no-offset` | **unscaled $\sigma_i$** | `(0.822, 0.178)` | `-0.01116 ± 0.00125` | **`60.1%`** | **`-2.813`** | **`-2.359`** |
   | `4-track-fixed` | **unscaled $\sigma_i$** | `(0.699, 0.301)` | `-0.01083 ± 0.00149` | **`47.4%`** | **`-2.099`** | **`-1.852`** |
   | `no-offset` | Birge $s_B(\lambda)\sigma_i$* | `(0.327, 0.673)` | `-0.01258 ± 0.00147` | `63.5%` | `-0.440` | `-0.112` |
   | `4-track-fixed` | Birge $s_B(\lambda)\sigma_i$* | `(0.316, 0.684)` | `-0.01197 ± 0.00163` | `40.3%` | `-0.354` | `-0.176` |

   (`*` **Normalization caveat on Birge-scaled cross-$\lambda$ weights:** scaling each $\lambda$ separately by $s_B(\lambda)$ without retaining the Gaussian Jacobian $-N\ln s_B(\lambda)$ drops $\approx 1.59$ nats between $s_B(1.0)=1.18725$ and $s_B(0.0)=1.18616$ for `no-off`, flipping $w_0^{\text{free}}$ from `0.822` to `0.327`. Unscaled $\sigma_i$ is therefore the self-consistent cross-$\lambda$ likelihood; Birge-scaled mixtures are reported alongside it for completeness. Under the theory-fixed hypotheses, $w_1^{\text{CB}} = 0.99999996$ / $0.99962$ unscaled.)

   1D profile-integrated Bayes factors $\ln B = \ln(Z_{\text{th}}/Z_{\text{free}})$ (uniform prior width $0.02$ on $\alpha$, bimodal-safe over $\alpha \in [-0.022, -0.004]$):

   | Specification | $s_B$ | Unscaled $\ln B_{\text{CB}}$ | Unscaled $\ln B_{\text{MC}}$ | Birge $\ln B_{\text{CB}}$ | Birge $\ln B_{\text{MC}}$ |
   |---|---|---|---|---|---|
   | `Liu raw (r=0, MAP nat)` | `1.1926` | `-13.342` | `-12.657` | `-8.549` | `-8.231` |
   | `S1+S2(0.0,+P+T) no-off` | `1.1862` | `-19.632` | `-18.346` | `-13.221` | `-12.276` |
   | `S1+S2(0.5,+P+T) no-off` | `1.1860` | `-8.441` | `-7.563` | `-5.246` | `-4.604` |
   | `S1+S2(1.0,+P+T) no-off` | `1.1873` | `-1.087` | `-0.633` | `-0.044` | `+0.283` |
   | `S1+S2(0.0,+P+T) 4-track` | `1.1828` | `-9.606` | `-8.991` | `-6.011` | `-5.560` |
   | `S1+S2(1.0,+P+T) 4-track` | `1.1835` | `-0.900` | `-0.653` | `+0.025` | `+0.203` |
   | `S1+S2(0.5,+P+T) dT_C*` | `1.1828` | `-2.498` | `-1.940` | `-1.136` | `-0.728` |
   | `S1+S2(1.0,+P+T) dT_C*` | `1.1841` | `+1.887` | `+2.055` | `+1.957` | `+2.077` |

   Birge-scaled `Liu raw` (`-8.549` CB / `-8.231` MC) aligns closely with Liu (2026)'s Laplace-approximated Birge-scaled `exp(-9.7)` / `exp(-8.9)`, while showing directly that the evidence ratio spans nearly 15 nats across $\lambda \in \{0, 1\}$ and Track-C selection.
2. **Josephson hyperscaling $3\zeta + \alpha - 2 = 0$ (80-dps Arb):** Against Goldner et al. (1993) $\zeta = 0.6705(6)$, every `M1` model (`λ=0..1`, `DROP`) sits within $0.74\sigma$. Against Adriaans (1993) $\zeta = 0.67016(8)$, `M0` sits at $4.50\sigma$, `S1+S2(1.0)` no-off at $2.28\sigma$, and `4-track` at $1.08\sigma$ ($\lambda=1$) / $0.33\sigma$ ($\lambda=0.5$).
3. **`L`-knowledge power budget:** Achieving $5\sigma$ discrimination on a `0.00255` gap requires an independent determination of $L = E + e A_-/\alpha$ to $\sigma_L \le 200\text{ J mol}^{-1}\text{K}^{-1}$ (from $C_p$ outside $|t|<10^{-2}$).

---

## Dynamic Primary-Source Printed-PDF Audit

`scripts/audit_literature.py` (`data/audit_report.json`) strictly separates **`12` `checked_by_calculation`** entries (**`6` programmatically flagged** by threshold comparison, zero hardcoded booleans) from **`16` `manual_reading_only`** entries. Flagged items: `AUD-03` (Segment-3 `|d(T_n-T_q)/dT| = 0.09055%` vs Lipa Sec. IV.C `< 0.0075%`, `12.1x`), `AUD-04` (exact CB2020 `α = -0.015262` vs rounded `-0.01525`), `AUD-06` (`M1 LS Z_CB = 4.693` vs Liu `4.6`, `2.03% > 2.0%`), `AUD-08` (`M1 L~50 Z_CB = 5.836` vs Liu `6.2`, `5.88%`), `AUD-11` (adding 12 `T > 0` pairs cuts `Seg3+B+C+D` RMS from `105.1` to `91.0 pK`, `-13.4%`), and `AUD-12` (Lipa Abstract `0.002` vs Table II statistical `0.0011` on `A+/A-`). `AUD-09` passes (`c1_free_alpha_free` `Δχ² = 3.85` vs `#9822` rev-2 `3.2`, within `25%`), and `AUD-10` passes (`1.290` vs `#12650`'s `1.286`, `0.31%`; earlier false correction to `#12650` withdrawn).

## Independent Zero-Dependency ISO C++17 Cross-Check

Compiled with `g++ -std=c++17 -O2 -Wall -Wextra -Werror` (zero warnings, `src/cpp_crosscheck.cpp`, `data/cpp_crosscheck.json`):
- Exact SHA-1 match (`291cdb...`), `1,720` window rows, `819` pairs, `82` singletons.
- `S2` `B+C+D` linear, `Seg3+B+C+D` quad, and `Seg3+B+C+D+P1(+)+P2(+u)` quad agree with Python `T3` to **`< 5e-9`** (`0.09496058%`, `90.97310683 pK`).
- `M0` agrees to **`2.5e-10`** (`Z_CB = 11.06447013`); `M1` LS raw agrees to **`0.0022σ`** (`Z_CB = 4.69541869`).
- Deterministic `200`-trial Monte Carlo verifies $\hat{r}_{\mathrm{MLE}}$ unbiasedness (`mean_r = 0.6942` vs true `0.6950`, `std = 0.0268` vs Fisher `0.0282`) and `M0`/`M1` recovery at true $\alpha_{\text{CB}}$ (explicitly noting that with modest $L = 50$ and $a_+ = -0.04$, `M0` itself remains nearly unbiased: `mean_alpha_M0 = -0.015275`, showing that omitted-term bias depends strongly on the realized $L$).
