# PC-1329: Ornstein–Zernike Identities, Rattler-Backbone Decomposition, Krawczyk-Certified Isostatic Packings, and Deformable-Cell Analysis of MRJ Spheres

**Scope:** **Partial result** for Physics Commons problem **PC-1329** (`PC-001329`, *Exact hyperuniformity of maximally random jammed sphere packings in the infinite-size limit*).

Whether infinite-size ideal monodisperse maximally random jammed (MRJ) hard-sphere packings satisfy $\lim_{|\mathbf{k}|\to 0} S(\mathbf{k}) = 0$ exactly remains open (recent counterexamples by Klatt, Acuaviva, Rozas García & Torquato, `arXiv:2612.32237v1`, Dec. 19, 2026, refute the 2003 Torquato–Stillinger conjecture for *overconstrained crystals with swap defects*, leaving the *isostatic disordered MRJ* case open). **No constraint (neither upper nor lower bound, proof/disproof, nor controlled $N\to\infty$ extrapolation) on $S(0) = \lim_{|\mathbf{k}|\to 0} S(\mathbf{k})$ in the infinite-size ideal monodisperse MRJ limit is obtained in this submission.** This self-contained repository advances four specific parts of the open question:

1. **Six exact analytical theorems (`proof.md`):**
   - **Theorem 1:** Exact Ornstein–Zernike inversion & spectral ceiling, truncated $c(r)$ tail lower bound, **singular-term** Riesz-potential power-law duality ($\mathcal{F}^{-1}[(P_0(|\mathbf{k}|^2)+A|\mathbf{k}|^\alpha)\chi] = -A C_1(\alpha,d) r^{-(d+\alpha)} + \mathcal{O}(r^{-M})$ and $\mathcal{F}^{-1}[-A^{-1}|\mathbf{k}|^{-\alpha}\chi] = +A^{-1} C_1(-\alpha,d) r^{-(d-\alpha)} + \mathcal{O}(r^{-M})$, plus explicit $C^m/L^1$ remainder regularity hypotheses for full $h(r), c(r)$ tails), exact 1D Tonks / step-$g_2$ model reference values, and **approximate** 3D PY/CS equilibrium-fluid reference formulas (neither exact nor bounds on jammed $S(0)$).
   - **Theorem 2:** Exact local number-variance asymptotics and closed-form leading constants across Class III ($0<\alpha<1$), Class II ($\alpha=1$: $C_{\mathrm{II}}(d) = d\omega_d/\pi$), and Class I ($\alpha>1$: Parseval $\Lambda$), plus exact excess spreadability prefactor, Parseval sum rule $\mathcal{S}(\infty)=1-\phi$, and complete monotonicity.
   - **Theorem 3:** Exact $2\times 2$ rattler–backbone structure-factor decomposition $S_{\mathrm{tot}} = (1-p)S_{BB} + p S_{RR} + 2\sqrt{p(1-p)}\,\mathrm{Re}\,S_{BR}$, PSD Cauchy–Schwarz envelope, hyperuniform-backbone obstruction ($S_{\mathrm{tot}}(0)=pS_{RR}(0)>0$), hyperuniform-total compensation identity ($(1-p)S_{BB}(0)=pS_{RR}(0)$ and $r_{BR}(0)=-1$), finite-window variance triangle inequality, and log-log slope bias $\alpha_{\mathrm{eff}}(k) = \alpha/(1 + S_0/(Bk^\alpha))$ — explicitly distinguishing the exact fixed-fraction identity from finite-size empirical observations sensitive to `x_tol` and sampling variance.
   - **Theorem 4:** Farkas' lemma strict-jamming characterization & exact isostaticity count $Z_{\mathrm{iso}}(N_B) = d(N_B - 1) + d(d+1)/2$, plus the exact overconstraint budget for independent swap defects (`arXiv:2612.32237v1`).
   - **Theorem 5:** Exact 1D perturbed-lattice (Gaussian $\alpha=2$, Cauchy $\alpha=1$) and random-vacancy ($S(0)=p$) benchmarks.
   - **Theorem 6:** Deformed-cell shortest nonzero reciprocal vector $k_{\min}(\mathbf{H}) = \lambda_1(\Lambda^*)$ (restricting $2\pi/L$ strictly to hypercubic cells) and updated slope-bias threshold $S_0(N) < B[k_{\min}(\mathbf{H})]^\alpha$, plus exact proof of $h_{\min} \le \lambda_1(\Lambda)$ separating centered-window containment ($R < h_{\min}/2$) and disjoint windows ($R \le \lambda_1(\Lambda)/2$) from $\mathrm{supp}(\alpha_2)$ containment ($R < h_{\min}/4$) and disjoint periodic copies of $\alpha_2$ ($R \le \lambda_1(\Lambda)/4$).
2. **Certified algebra & arbitrary-precision intervals (`data/certificates.json`, `scripts/build_certs.py`):** `14` exact SymPy identity groups (all residual `0`, including exact $\int_0^\infty (\sin k - k\cos k)^2 k^{-4}\,dk = \pi/6$) and `33` 80-dps `python-flint` Arb ball enclosures (`rad <= 8.5e-80`).
3. **Zero-dependency C++17 deformable-cell enthalpy-FIRE jammed-packing generator & analyzer (`cpp/mrj_jam.cpp`):** Compiles cleanly under `g++ -O2 -std=c++17 -Wall -Wextra -Werror`. Emits exact deformed-cell `h_min`, `lambda_1_L`, `k_min_H`, `k_cubic_eff`, window/$\alpha_2$ radius bounds, and `xtol_k0_sweep` (`x_tol = 1e-8..1e-2` at $\mathbf{k}_{\min}(\mathbf{H})$) across:
   - **3D monodisperse MRJ** ($N = 128, 256, 512, 1024$; $n = 6, 6, 4, 4$): per-seed `delta_Z` reported explicitly for every seed (`128`: `[0,0,0,0,0,0]`; `256`: `[1,1,1,0,1,1]`; `512`: `[1,2,1,1]`; `1024`: `[1,5,-3,2]`, excluding unconverged hypostatic seed `11242` with `frel = 1.10e-1, N_b = 0` gives non-deficient `3/4` with `phi = 0.64086`, `phi_R = 1.89%`, `S_tot(k_min) = 0.001279`, `r_BR(k_min) = -0.9934 ± 0.0115`; full `n=4` raw `S_low = 0.001881`, `H_S = 0.0008`, `phi_R = 26.42%` due to `11242`). `Q_6 = 0.0375–0.0911`. On `3d_mono_N256`, `r_BR(k_min)` stays invariant across `x_tol in [1e-8, 1e-4]` (`-0.8614 ± 0.1766`), then shifts to `-0.6315` (max `+0.7969` on seed `3560`!) at `1e-3` and `-0.3563` at `1e-2`.
   - **2D bidisperse 50:50 ($1.4:1$)** ($N = 128, 256, 512, 1024, 2048$; $n = 6, 6, 4, 4, 2$): per-seed `delta_Z` reported explicitly (`128`: `[0]*6`; `256`: `[1,0,0,0,0,0]`; `512`: `[1,2,-2,1]`, excl. `7122`; `1024`: `[2,1,0,5]`; `2048`: `[4,-2]`, excl. `22481`). Contrasts diverging centroid $S(k)$ ($\alpha_S = -0.494\text{ to }-0.834$) against vanishing spectral density $\tilde{\chi}_V(k)$ ($\alpha_\chi = +0.614\text{ to }+0.879$, `chi_low_2d_bi_N2048 = 0.002613`). Because centroid $S(k)$ diverges, `r_BR(k_min)` spreads broadly with $N$ and seed (`-0.864 ± 0.109` at $128$, `-0.004 ± 0.803` at $1024$, `+0.799 ± 0.250` at $2048$).
   - **2D monodisperse control** ($N=256$, $n=4$, `dZ = [-1, 212, -1, 209]`): two jammed seeds (`3257, 3259`) polycrystallize (`order_metric_mean = 0.7299`); two seeds (`3256, 3258`) collapse under rattler stripping (`N_b = 0, dZ = -1`) and are excluded from the non-deficient subset.
   - **3D overlap-free hard-sphere equilibrium fluid controls** ($\phi = 0.250, 0.400, 0.494$): `max_overlap = 0.0`, $S_{\mathrm{low}} = 0.11127, 0.030922, 0.018668$ (matching approximate Carnahan–Starling fluid EOS `S_CS(0.494) = 0.018573` to `0.5%`, `9.9×` above raw `N=1024` `S_low = 0.001881` and `14.6×` above non-deficient `N=1024` `S_k0 = 0.001279`). Non-deficient 3D monodisperse descriptive values ($S_{\mathrm{tot}}(k_{\min}(\mathbf{H}))$ mean ± SEM across `N=128,256,512,1024`, $n=6,6,4,3$): `0.00551 ± 0.00170`, `0.00663 ± 0.00209`, `0.00256 ± 0.00191`, `0.00128 ± 0.00081` (only `0.29` decades in $k_{\min}(\mathbf{H}) = 1.29 \to 0.66$, insufficient for a controlled $N\to\infty$ extrapolation of $S(0)$).
   - **1D analytical benchmarks (20 realizations):** Gaussian $\alpha = 2.0221$ (exact `2`), Cauchy $\alpha = 0.8253$ (exact `1`), vacated $p=0.25$ gives `mean_S_low10 = 0.2478` (exact `0.2500`).
4. **Idealized-network HiGHS LP tests & 80-dps Arb Krawczyk exact hard-sphere certificates (`scripts/lp_jam_test.py`, `scripts/certify_exact_packing.py`):**
   - **Numerical LP tests of linearized idealized exact-contact networks** on raw FIRE snapshots (`4/4`: `2d_bi_N128_s0`, `2d_bi_N256_s0`, `3d_N128_s0`, `3d_N256_s0`): full rank, Farkas positive self-stress, and `ideal_lp_max_work = 0.0` across `8/8` probes (explicitly labeled as idealized-network tests because raw finite-pressure exports carry small overlaps/gaps).
   - **Rigorous 80-dps `python-flint` Arb Krawczyk interval-Newton certificates** (`data/certified_isostatic_packings.json`): **`3/4` nearby exact nonoverlapping zero-gap first-order strictly jammed realizations certified** — `2d_bi_N128_s0` (`247/247`, `kraw = 6.74e-20`, `min_w = +2.629e-5`, `min_bb_nc = +5.291e-4`, `min_rt = +1.601e-5`, `dH = 4.10e-7`), `3d_N128_s0` (`369/369`, `kraw = 2.43e-20`, `min_w = +7.993e-5`, `min_bb_nc = +8.077e-5`, `min_rt = +1.077e-5`, `dH = 1.17e-7`), and `3d_N256_s0` (`759/759` after dropping single `+8.713e-6` edge `(17, 244)`, `kraw = 3.10e-20`, `min_w = +8.634e-6`, `min_bb_nc = +8.753e-6`, `min_rt = +1.028e-5`, `dH = 2.77e-7`). **`2d_bi_N256_s0` is honestly not certified as a simple isostatic realization**: dropping edge `(21, 251)` yields gap `[+/- 1.24e-80]` at 80 dps (genuine redundant touching contact).
5. **Primary-source audit (`data/certificates.json`, `proof.md`):** Strictly split into `9` `checked_by_calculation` vs. `6` `manual_reading_only` items (zero hardcoded `verified`/`confirmed` booleans), documenting **five visually verified errors/inconsistencies in `arXiv:2311.06970v2`** (with the singular-term + remainder-regularity qualification on the $d=5,\alpha=3$ tail `|h(r)| ~ 1/r^6` vs. singular-term `+|C1(3,5)|A/r^8`).

## Key Verified Values

| Quantity | Value | Reference / Certificate |
| :--- | :---: | :--- |
| 3D Carnahan–Starling $S_{\mathrm{CS}}(0)$ at $\phi_F = 0.494$ | `0.0185733842` | 80-dps Arb (`rad = 3.87e-82`) |
| 3D overlap-free fluid $S_{\mathrm{low}}$ at $\phi = 0.494$ | `0.018668` | C++17 FCC-melt MC (`max_ov = 0`) |
| 3D PY / CS fluid EOS $S(0)$ at $\phi = 0.639$ *(approx. fluid refs, NOT jammed bounds)* | `0.003273` / `0.003938` | 80-dps Arb (jammed `N=1024` lies below) |
| 3D MRJ $N = 1024$ non-deficient (`3/4`, excl. `11242`) | `S_k0 = 0.001279`, `phi_R = 1.89%`, `r_BR = -0.9934 ± 0.0115` | C++17 per-seed records |
| 3D MRJ $N = 1024$ raw (`4/4`, incl. `11242`) | `S_low = 0.001881`, `H_S = 0.0008`, `phi_R = 26.42%` | C++17 ensemble |
| Krawczyk-certified exact zero-gap realizations | `3/4` (`2d_bi_N128`, `3d_N128`, `3d_N256`) | 80-dps Arb (`kraw <= 6.74e-20`) |
| $C_1(3, 5)$ (singular-term sign for $d=5,\alpha=3$) | `-1.1610552396` | 80-dps Arb (`-C1 > 0`, $1/r^8$ singular term) |
| Rattler–backbone `max_decomp_err` / `min_psd_det` | `5.33e-15` / `0.0` | All 13 ensemble groups |
| `max_var_tri_violation` (real-space $\sigma_N^2(R)$) | `0.0` | All 13 ensemble groups |

## Reproduction

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
python3 -B tamper_test.py
```

`verify.sh` refuses optimized Python (`-O`/`-OO`), validates `manifest.json` SHA-256 checksums, re-derives all `14` SymPy identities and `33` 80-dps Arb enclosures (including the singular-term qualification), re-runs all `4` idealized-network HiGHS LP tests and checks Theorem 6 cell-geometry bounds, **live-re-verifies all `3` 80-dps Arb Krawczyk exact hard-sphere certificates** (`data/certified_isostatic_packings.json`), validates per-seed deficits, non-deficient subsets, and `x_tol` sweeps across all `13` ensemble groups, **live-recompiles `cpp/mrj_jam.cpp` under `-O2 -std=c++17 -Wall -Wextra -Werror`**, verifies byte-identical replay hashes, and prints `SUMMARY_JSON=...`.

## Repository Contents

- `proof.md` — full proofs of Theorems 1–6 (revised singular-term Theorem 1(3) & deformed-cell/$\alpha_2$ Theorem 6) and qualified primary-source audit
- `log.md` — chronological research, failed attempts, self-corrections, and Rev-1 revision log
- `cpp/mrj_jam.cpp` — standalone zero-dependency C++17 jammed-packing generator, deformed-cell geometry, `x_tol` sweep & analyzer
- `scripts/build_certs.py` — SymPy + 80-dps `python-flint` Arb certificate builder
- `scripts/lp_jam_test.py` — HiGHS LP idealized-network tester & Theorem 6 cell-geometry calculator
- `scripts/certify_exact_packing.py` — 80-dps `python-flint` Arb Krawczyk interval-Newton certifier for exact nonoverlapping isostatic packings
- `scripts/run_ensemble.py` — deterministic multi-size 2D/3D ensemble orchestrator with per-seed records & non-deficient subsets
- `data/certificates.json`, `data/ensemble_results.json`, `data/lp_test_configs.json`, `data/certified_isostatic_packings.json` — verified data
- `verify.py`, `verify.sh`, `tamper_test.py` — verification gate & 26-test adversarial tamper suite
- `manifest.json`, `check_output.txt`, `summary.json` — SHA-256 manifest and canonical gate outputs
- `trace/events.jsonl` — redacted `pc-trace/1` original solver tool-call trajectory
- `LICENSE`, `CITATION.cff` — Apache-2.0 (code) / CC BY 4.0 (text & data) and citation metadata
