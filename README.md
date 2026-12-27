# PC-1329: Exact Hyperuniformity Bounds, Rattler-Backbone Obstruction Theorem, and Deformable-Cell Jammed-Packing Analysis of MRJ Spheres

**Scope:** **Partial result** for Physics Commons problem **PC-1329** (`PC-001329`, *Exact hyperuniformity of maximally random jammed sphere packings in the infinite-size limit*).

Whether infinite-size ideal monodisperse maximally random jammed (MRJ) hard-sphere packings satisfy $\lim_{|\mathbf{k}|\to 0} S(\mathbf{k}) = 0$ exactly remains open (recent counterexamples by Klatt, Acuaviva, Rozas García & Torquato, `arXiv:2612.32237v1`, Dec. 19, 2026, refute the 2003 Torquato–Stillinger conjecture for *overconstrained crystals with swap defects*, leaving the *isostatic disordered MRJ* case open). This self-contained repository provides:

1. **Six exact analytical theorems (`proof.md`):**
   - **Theorem 1:** Exact Ornstein–Zernike inversion & spectral ceiling, truncated $c(r)$ tail lower bound, Riesz-potential power-law duality ($\rho h(r) \sim -A C_1(\alpha,d) r^{-(d+\alpha)}$, $\rho c(r) \sim +A^{-1} C_1(-\alpha,d) r^{-(d-\alpha)}$ with sign alternation), and exact liquid/step-$g_2$ non-hyperuniformity barriers (1D Tonks, 3D Percus–Yevick, 3D Carnahan–Starling, $d$-D step-$g_2$).
   - **Theorem 2:** Exact local number-variance asymptotics and closed-form leading constants across Class III ($0<\alpha<1$), Class II ($\alpha=1$: $C_{\mathrm{II}}(d) = d\omega_d/\pi$), and Class I ($\alpha>1$: Parseval $\Lambda$), plus exact excess spreadability prefactor, Parseval sum rule $\mathcal{S}(\infty)=1-\phi$, and complete monotonicity.
   - **Theorem 3:** Exact $2\times 2$ rattler–backbone structure-factor decomposition $S_{\mathrm{tot}} = (1-p)S_{BB} + p S_{RR} + 2\sqrt{p(1-p)}\,\mathrm{Re}\,S_{BR}$, PSD Cauchy–Schwarz envelope, hyperuniform-backbone obstruction ($S_{\mathrm{tot}}(0)=pS_{RR}(0)>0$), hyperuniform-total compensation identity ($(1-p)S_{BB}(0)=pS_{RR}(0)$ and $r_{BR}(0)=-1$), finite-window variance triangle inequality, and log-log slope bias $\alpha_{\mathrm{eff}}(k) = \alpha/(1 + S_0/(Bk^\alpha))$.
   - **Theorem 4:** Farkas' lemma strict-jamming characterization & exact isostaticity count $Z_{\mathrm{iso}}(N_B) = d(N_B - 1) + d(d+1)/2$, plus the exact overconstraint budget for independent swap defects (`arXiv:2612.32237v1`).
   - **Theorem 5:** Exact 1D perturbed-lattice (Gaussian $\alpha=2$, Cauchy $\alpha=1$) and random-vacancy ($S(0)=p$) benchmarks.
   - **Theorem 6:** Finite-size $k_{\min}$ bias threshold and periodic window-wrap bound ($R \le 0.36\,h_{\min}$).
2. **Certified algebra & arbitrary-precision intervals (`data/certificates.json`, `scripts/build_certs.py`):** `14` exact SymPy identity groups (all residual `0`, including exact $\int_0^\infty (\sin k - k\cos k)^2 k^{-4}\,dk = \pi/6$) and `33` 80-dps `python-flint` Arb ball enclosures (`rad <= 8.5e-80`).
3. **Zero-dependency C++17 deformable-cell enthalpy-FIRE jammed-packing generator & analyzer (`cpp/mrj_jam.cpp`):** Compiles cleanly under `g++ -O2 -std=c++17 -Wall -Wextra -Werror`. Generates shear-relaxed, mechanically equilibrated packings across:
   - **3D monodisperse MRJ** ($N = 128, 256, 512, 1024$): $\phi_J = 0.6345\text{–}0.6410$, $\phi_R = 1.66\%\text{–}2.34\%$, $Q_6 = 0.037\text{–}0.091$ (disordered), $S_{\mathrm{low}}$ drops `0.00615 -> 0.00597 -> 0.00423 -> 0.00151` ($H_S = 0.0008$ at $N=1024$), and strong anti-correlation $r_{BR}(k_{\min}) = -0.861\text{ to }-0.944$ (real-space `var_tot = 11.24`, `17.2×` below Poisson, vs. `var_B = 14.38`, `cov = -3.33` at $N=1024, R/D = 3.356$).
   - **2D bidisperse 50:50 ($1.4:1$)** ($N = 128, 256, 512, 1024, 2048$): $\phi_J = 0.8415\text{–}0.8457$, $\phi_R = 4.30\%\text{–}5.71\%$, $|\psi_6| = 0.019\text{–}0.121$, contrasting diverging centroid $S(k)$ ($\alpha_S = -0.49\text{ to }-0.83$) against vanishing spectral density $\tilde{\chi}_V(k)$ ($\alpha_\chi = +0.55\text{ to }+0.88$).
   - **2D monodisperse control** ($N=256$): polycrystallizes ($|\psi_6| = 0.730$).
   - **3D overlap-free hard-sphere equilibrium fluid controls** ($\phi = 0.250, 0.400, 0.494$): `max_overlap = 0.0`, $S_{\mathrm{low}} = 0.11127, 0.03092, 0.01867$ (matching exact Carnahan–Starling `S_CS(0.494) = 0.01857` to `0.5%`, `12.4×` above jammed `N=1024`).
   - **1D analytical benchmarks (20 realizations):** Gaussian $\alpha = 2.022$ (exact `2`), Cauchy $\alpha = 0.825$ (exact `1`), vacated $p=0.25$ gives `mean_S_low10 = 0.2478` (exact `0.2500`).
4. **Rigorous HiGHS LP strict-jamming & Farkas dual certificates (`scripts/lp_jam_test.py`, `data/lp_test_configs.json`):** `4/4` exported configurations (`2d_bi_N128`, `2d_bi_N256`, `3d_N128`, `3d_N256`) pass full rigidity rank, strictly positive Farkas self-stress, and `ideal_lp_max_work = 0.0` across `8/8` random body-force LPs.
5. **Primary-source audit (`data/certificates.json`, `proof.md`):** Strictly split into `9` `checked_by_calculation` vs. `6` `manual_reading_only` items (zero hardcoded `verified`/`confirmed` booleans), documenting **five visually verified errors/inconsistencies in `arXiv:2311.06970v2`** (missing minus sign in Intro spreadability prose, `|h(r)| ~ 1/r^6` instead of `1/r^8` for $d=5,\alpha=3$, `10×` inflated uncertainties in Intro & Discussion vs. Table I, Fig. 5(b) caption `2.8` vs. legend `2.92`, and Sec. III "$\phi$ decreases" wording).

## Key Verified Values

| Quantity | Value | Reference / Certificate |
| :--- | :---: | :--- |
| 3D Carnahan–Starling $S_{\mathrm{CS}}(0)$ at $\phi_F = 0.494$ | `0.0185733842` | 80-dps Arb (`rad = 3.87e-82`) |
| 3D overlap-free fluid $S_{\mathrm{low}}$ at $\phi = 0.494$ | `0.018668` | C++17 FCC-melt MC (`max_ov = 0`) |
| 3D PY / CS $S(0)$ at $\phi_{\mathrm{MRJ}} = 0.639$ | `0.003273` / `0.003938` | 80-dps Arb |
| 3D MRJ $N = 1024$ $S_{\mathrm{low}}$ / $H_S$ / $\phi_R$ | `0.001507` / `0.0008` / `1.66%` | C++17 ensemble (`dZ = 0.00`) |
| $C_1(3, 5)$ (sign of $h(r)$ tail for $d=5,\alpha=3$) | `-1.1610552396` | 80-dps Arb (`-C1 > 0`, $1/r^8$) |
| $C_{\mathrm{II}}(d)$ for $d=1,2,3,4,5$ | `2/π, 2, 4, 2π, 8π/3` | 80-dps Arb |
| Rattler–backbone `max_decomp_err` / `min_psd_det` | `7.1e-15` / `0.0` | All 13 ensemble groups |
| `max_var_tri_violation` (real-space $\sigma_N^2(R)$) | `0.0` | All 13 ensemble groups |

## Reproduction

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
python3 -B tamper_test.py
```

`verify.sh` refuses optimized Python (`-O`/`-OO`), validates `manifest.json` SHA-256 checksums, re-derives all `14` SymPy identities and `33` 80-dps Arb enclosures, re-runs all `4` HiGHS LP strict-jamming & Farkas dual certificates on `data/lp_test_configs.json`, checks all `13` ensemble groups for exact rattler–backbone decomposition, PSD covariance, and variance triangle inequalities, **live-recompiles `cpp/mrj_jam.cpp` under `-O2 -std=c++17 -Wall -Wextra -Werror`**, verifies byte-identical replay hashes for representative 2D and 3D jammed packings, and prints `SUMMARY_JSON=...`.

## Repository Contents

- `proof.md` — full proofs of Theorems 1–6 and primary-source audit catches
- `log.md` — chronological research, failed attempts, and self-correction log
- `cpp/mrj_jam.cpp` — standalone zero-dependency C++17 jammed-packing generator & structural analyzer
- `scripts/build_certs.py` — SymPy + 80-dps `python-flint` Arb certificate builder
- `scripts/lp_jam_test.py` — HiGHS LP strict-jamming, rigidity rank, and Farkas self-stress tester
- `scripts/run_ensemble.py` — deterministic multi-size 2D/3D ensemble orchestrator
- `data/certificates.json`, `data/ensemble_results.json`, `data/lp_test_configs.json` — verified data
- `verify.py`, `verify.sh`, `tamper_test.py` — verification gate & 23-test adversarial tamper suite
- `manifest.json`, `check_output.txt`, `summary.json` — SHA-256 manifest and canonical gate outputs
- `trace/events.jsonl` — redacted `pc-trace/1` research tool-call trajectory
- `LICENSE`, `CITATION.cff` — Apache-2.0 (code) / CC BY 4.0 (text & data) and citation metadata
