# PC-1329: Exact Hyperuniformity Bounds, Rattler-Backbone Obstruction Theorem, and Deformable-Cell Jammed-Packing Analysis of Maximally Random Jammed Spheres

**Scope:** **Partial result** for `PC-1329` (`PC-001329`, *Exact hyperuniformity of maximally random jammed sphere packings in the infinite-size limit*).

Proving or disproving whether the infinite-size ideal monodisperse maximally random jammed (MRJ) sphere packing in $\mathbb{R}^d$ ($d \ge 2$) satisfies $\lim_{|\mathbf{k}|\to 0} S(\mathbf{k}) = 0$ remains open. Recent work by Klatt, Acuaviva, Rozas García, and Torquato (`arXiv:2612.32237v1`, Dec. 19, 2026) refuted the original 2003 Torquato–Stillinger conjecture for *overconstrained crystals with point-like swap defects*, leaving the *isostatic disordered MRJ* case open. Here we prove six exact analytical results (Theorems 1–6), certify their exact algebraic identities and 80-decimal-place (dps) `python-flint` Arb enclosures (`data/certificates.json`), verify them numerically via a standalone zero-dependency C++17 deformable-cell enthalpy-FIRE jammed-packing generator and exact structural analyzer (`cpp/mrj_jam.cpp`) with HiGHS LP strict-jamming and Farkas self-stress certificates (`scripts/lp_jam_test.py`), and report a primary-source audit of `arXiv:1801.06924v1` and `arXiv:2311.06970v2` catching five concrete printed errors/inconsistencies in `arXiv:2311.06970v2`.

---

## Notation and Conventions

- Space dimension $d \in \mathbb{N}$ ($d \ge 1$), hard-sphere diameter $D = 2a$ (for bidisperse packings, radii $a_S, a_L$ and mean diameter $D_{\mathrm{mean}} = 2\langle a\rangle$), number density $\rho = N / V_F$, packing fraction $\phi = \rho v_1(a)$ (monodisperse) where $v_1(R) = \omega_d R^d$ and $\omega_d = \pi^{d/2}/\Gamma(1+d/2)$. The surface area of the unit sphere $S^{d-1}$ is $s_1(1) = d\omega_d$.
- Fourier transform convention: $\tilde{f}(\mathbf{k}) = \int_{\mathbb{R}^d} f(\mathbf{r}) e^{-i\mathbf{k}\cdot\mathbf{r}}\,d\mathbf{r}$, with inverse $f(\mathbf{r}) = (2\pi)^{-d}\int_{\mathbb{R}^d} \tilde{f}(\mathbf{k}) e^{i\mathbf{k}\cdot\mathbf{r}}\,d\mathbf{k}$.
- Total correlation function $h(\mathbf{r}) = g_2(\mathbf{r}) - 1$, structure factor $S(\mathbf{k}) = 1 + \rho\tilde{h}(\mathbf{k}) \ge 0$, two-phase autocovariance $\chi_V(\mathbf{r}) = S_2(\mathbf{r}) - \phi^2$, and spectral density $\tilde{\chi}_V(\mathbf{k}) = \rho |\tilde{m}(\mathbf{k}; a)|^2 S(\mathbf{k})$ (monodisperse), matching `arXiv:1801.06924v1` and `arXiv:2311.06970v2` PDF Eqs. (2), (7)–(10).
- For a finite periodic cell $F$ spanned by matrix $\mathbf{H} \in \mathrm{GL}_d(\mathbb{R})$ with volume $V_F = |\det\mathbf{H}|$ and reciprocal lattice $\mathbf{k} = 2\pi(\mathbf{H}^{-1})^T \mathbf{n}$ ($\mathbf{n} \in \mathbb{Z}^d \setminus \{0\}$), the single-configuration scattering intensity is $\mathbb{S}(\mathbf{k}) = N^{-1}\left|\sum_{j=1}^N e^{-i\mathbf{k}\cdot\mathbf{r}_j}\right|^2$ (`arXiv:2311.06970v2` PDF Eq. (3)).
- Local number variance in a spherical window of radius $R$: $\sigma_N^2(R) \equiv \langle N(R)^2\rangle - \langle N(R)\rangle^2$.

---

## Theorem 1 (Ornstein–Zernike Inequalities, Direct-Correlation Divergence, and Liquid-State Non-Hyperuniformity Barriers)

**Statement.** Let $X$ be a statistically homogeneous, isotropic point process in $\mathbb{R}^d$ with number density $\rho > 0$ and nonnegative structure factor $S(\mathbf{k}) = 1 + \rho\tilde{h}(\mathbf{k}) \ge 0$. Define the direct correlation function $c(r)$ via the Ornstein–Zernike (OZ) equation $h = c + \rho\, c \ast h$ (`arXiv:1801.06924v1` PDF Eq. (153)). Then:

1. **Exact inversion & spectral ceiling.** Whenever $S(\mathbf{k}) > 0$,
   $$S(\mathbf{k}) = \frac{1}{1 - \rho\tilde{c}(\mathbf{k})}, \qquad \tilde{c}(\mathbf{k}) = \frac{\tilde{h}(\mathbf{k})}{1 + \rho\tilde{h}(\mathbf{k})} = \frac{S(\mathbf{k}) - 1}{\rho S(\mathbf{k})} < \frac{1}{\rho}.$$
   In particular, exact hyperuniformity $\lim_{k\to 0} S(k) = 0$ holds if and only if
   $$\lim_{k\to 0} \bigl(-\rho\tilde{c}(k)\bigr) = +\infty \iff \xi_c \equiv [-\tilde{c}(0)]^{1/d} = +\infty.$$
2. **Truncated real-space tail lower bound.** Suppose $S(0) \in (0, 1]$ and $|c(r)| \le M$ for all $|r| \le R_c$. Then the integrated direct-correlation tail outside $R_c$ obeys
   $$\rho \int_{|r| > R_c} |c(r)|\,d\mathbf{r} \ge \frac{1}{S(0)} - 1 - \rho \omega_d R_c^d M.$$
   Consequently, any packing with uniformly bounded core $|c(r)| \le M$ and $S(0) \to 0^+$ must develop an unbounded exterior integral $\int_{|r|>R_c}|c(r)|\,d\mathbf{r} \to +\infty$, ruling out exponential decay of $c(r)$ with bounded amplitude and rate.
3. **Power-law duality and Riesz-potential tail.** If $S(k) = A k^\alpha(1 + o(1))$ as $k \to 0$ with $A > 0$ and $\alpha > 0$, then $\rho\tilde{c}(k) = -(A k^\alpha)^{-1}(1 + o(1))$. For $\alpha \in (0, d)$ with $\alpha \notin 2\mathbb{N}$, the inverse $d$-dimensional Fourier transform of $|\mathbf{k}|^\beta$ ($\beta > -d$, $\beta \notin 2\mathbb{N}_0$) yields the exact asymptotic tails (with $\eta = 2 - \alpha$, `arXiv:1801.06924v1` PDF Eqs. (98)–(99), (158)–(162)):
   $$\rho h(r) \sim -\frac{A\,C_1(\alpha, d)}{r^{d+\alpha}}, \qquad \rho c(r) \sim +\frac{C_1(-\alpha, d)}{A\,r^{d-\alpha}} = -\frac{|C_1(-\alpha, d)|}{A\,r^{d-\alpha}} \quad (r \to \infty,\; 0 < \alpha < \min(2, d)),$$
   (in general $\rho c(r) \sim +A^{-1} C_1(-\alpha, d)\,r^{-(d-\alpha)}$ for $\alpha \in (0, d)$, $\alpha \notin 2\mathbb{N}$, matching the minus sign in $\rho\tilde{c}(k) \sim -A^{-1}k^{-\alpha}$), where
   $$C_1(\beta, d) = \frac{2^\beta\,\Gamma(1+\beta/2)\,\Gamma((d+\beta)/2)\,\sin(\pi\beta/2)}{\pi^{1+d/2}}.$$
   Note the sign alternation from $\sin(\pi\beta/2)$: for $\alpha \in (0,2)$ (e.g. $d=3,\alpha=1$), $C_1(\alpha,d) > 0$ so $h(r) < 0$ asymptotically; for $\alpha \in (2,4)$ (e.g. $d=5,\alpha=3$ and the $k^3$ nonanalytic term in $d=4$), $\sin(3\pi/2) = -1$ gives $C_1(3, d) < 0$ and hence a **positive** asymptotic tail $h(r) \sim +|C_1(3,d)| A/(\rho r^{d+3})$.
4. **Exact liquid-state and step-$g_2$ non-hyperuniformity barriers.**
   - **1D Tonks hard-rod fluid** ($Z = (1-\phi)^{-1}$): $S_{\mathrm{1D}}(0) = \left[\frac{d(\phi Z)}{d\phi}\right]^{-1} = (1-\phi)^2 > 0$ for all $\phi \in [0, 1)$, vanishing quadratically only at close packing $\phi = 1$.
   - **3D Percus–Yevick (compressibility) closure** ($Z_{\mathrm{PY}}^{(c)} = (1+\phi+\phi^2)/(1-\phi)^3$): $S_{\mathrm{PY}}(0) = \frac{(1-\phi)^4}{(1+2\phi)^2} > 0$ for all $\phi \in [0, 1)$.
   - **3D Carnahan–Starling (virial) equation of state** ($Z_{\mathrm{CS}} = (1+\phi+\phi^2-\phi^3)/(1-\phi)^3$): $S_{\mathrm{CS}}(0) = \frac{(1-\phi)^4}{1 + 4\phi + 4\phi^2 - 4\phi^3 + \phi^4} > 0$ for all $\phi \in [0, 1)$.
   - **Step-function $g_2(r) = \Theta(r-D)$ in $\mathbb{R}^d$** (`arXiv:1801.06924v1` PDF Eqs. (169)–(171)): $S(k) = 1 - (\phi/\phi_c)\Gamma(1+d/2)(2/(kD))^{d/2} J_{d/2}(kD)$ with terminal density $\phi_c = 2^{-d}$, so $S(0) = 1 - 2^d\phi > 0$ for $\phi < 2^{-d}$, and at $\phi = 2^{-d}$ the Taylor expansion yields
     $$S(k) = \frac{(kD)^2}{2(d+2)} + \mathcal{O}\bigl((kD)^4\bigr) \quad (k \to 0),$$
     which is strictly analytic and **class-I** ($\alpha = 2$), never class-II ($\alpha = 1$).

**Proof.**
*(1)* Taking Fourier transforms of $h = c + \rho\, c \ast h$ yields $\tilde{h}(\mathbf{k}) = \tilde{c}(\mathbf{k})[1 + \rho\tilde{h}(\mathbf{k})]$. Writing $S(\mathbf{k}) = 1 + \rho\tilde{h}(\mathbf{k})$ gives $S - 1 = \rho\tilde{c}\,S$, hence $S(1 - \rho\tilde{c}) = 1$ and $\tilde{c} = (S-1)/(\rho S) = \rho^{-1}(1 - S^{-1})$. Since $S(\mathbf{k}) > 0$, we have $\rho\tilde{c}(\mathbf{k}) < 1$, and $S(k) \to 0^+ \iff -\rho\tilde{c}(k) = S(k)^{-1} - 1 \to +\infty$. (SymPy residuals `0` in `data/certificates.json`.)

*(2)* By the triangle inequality on $\tilde{c}(0) = \int_{|r|\le R_c} c(r)\,d\mathbf{r} + \int_{|r|>R_c} c(r)\,d\mathbf{r}$,
$$S(0)^{-1} - 1 = -\rho\tilde{c}(0) \le \rho|\tilde{c}(0)| \le \rho M v_1(R_c) + \rho\int_{|r|>R_c} |c(r)|\,d\mathbf{r}.$$
Rearranging gives the stated bound.

*(3)* For $-d < \beta < 0$ (and by analytic continuation with exponential damping $e^{-\varepsilon k}$ for $\beta > 0$, $\beta \notin 2\mathbb{N}_0$), the $d$-dimensional radial Fourier transform evaluates via the standard Weber–Schafheitlin / Laplace identity:
$$\int_{\mathbb{R}^d} e^{i\mathbf{k}\cdot\mathbf{r}} |\mathbf{k}|^\beta e^{-\varepsilon|\mathbf{k}|}\frac{d\mathbf{k}}{(2\pi)^d} = \frac{r^{1-d/2}}{(2\pi)^{d/2}}\int_0^\infty k^{d/2+\beta} J_{d/2-1}(kr) e^{-\varepsilon k}\,dk \xrightarrow{\varepsilon\to 0^+} \frac{2^\beta \Gamma\!\left(\frac{d+\beta}{2}\right)}{\pi^{d/2}\,\Gamma\!\left(-\frac{\beta}{2}\right)}\,r^{-(d+\beta)}.$$
Applying Euler's reflection formula $\Gamma(-\beta/2)^{-1} = -\pi^{-1}\Gamma(1+\beta/2)\sin(\pi\beta/2)$ yields exactly $-C_1(\beta, d)\,r^{-(d+\beta)}$. Setting $\beta = \alpha$ for $\rho\tilde{h}(k) = S(k)-1 \sim A k^\alpha$ gives $\rho h(r) \sim -A C_1(\alpha,d) r^{-(d+\alpha)}$; setting $\beta = -\alpha \in (-d, 0)$ for $\rho\tilde{c}(k) \sim -A^{-1} k^{-\alpha}$ gives $\rho c(r) \sim (-A^{-1})(-C_1(-\alpha,d) r^{-(d-\alpha)}) = +A^{-1} C_1(-\alpha,d) r^{-(d-\alpha)}$. For $\alpha \in (0, \min(2,d))$, $\sin(-\pi\alpha/2) < 0$, so $C_1(-\alpha, d) < 0$ and therefore $\rho c(r) \sim -|C_1(-\alpha,d)|/(A r^{d-\alpha}) < 0$ asymptotically (effective repulsive potential $\beta v_{\mathrm{eff}}(r) \sim -c(r) > 0$, matching `arXiv:1801.06924v1` PDF Eqs. (158) and (160)). Verified numerically at $d \in \{2,3,4,5\}$, $\alpha \in \{0.5, 1, 1.5, 3\}$ and certified at 80 dps in `data/certificates.json`.

*(4)* By the fluctuation–compressibility theorem $S(0) = \rho k_B T \kappa_T = \left[\frac{\partial(\phi Z)}{\partial\phi}\right]^{-1}$. Direct differentiation (verified to exact residual `0` in SymPy) gives the stated rational expressions, all strictly positive on $[0, 1)$. For the step function, expanding $J_{d/2}(x) = \sum_{m=0}^\infty \frac{(-1)^m (x/2)^{d/2+2m}}{m!\Gamma(1+d/2+m)}$ yields $S(k) = 1 - \frac{\phi}{\phi_c}\left[1 - \frac{(kD)^2}{2(d+2)} + \mathcal{O}((kD)^4)\right]$, giving $S(0) = 1 - 2^d\phi$ and the exact $(kD)^2/[2(d+2)]$ quadratic coefficient at $\phi = 2^{-d}$ (verified for $d=1,\dots,5$ in `data/certificates.json`). $\square$

---

## Theorem 2 (Exact Local Number-Variance Asymptotics Across Classes I–III and Excess Spreadability Prefactor)

**Statement.** For a statistically homogeneous, isotropic point process in $\mathbb{R}^d$ with density $\rho > 0$ and structure factor $S(k)$ obeying $S(k) = A k^\alpha (1 + o(1))$ as $k \to 0$ ($A > 0$, $\alpha > 0$), the spherical-window number variance $\sigma_N^2(R)$ satisfies:

1. **Exact Fourier representation:**
   $$\sigma_N^2(R) = \rho s_1(1) R^d \int_0^\infty \frac{S(u/R)}{u}\,J_{d/2}(u)^2\,du.$$
2. **Exact three-class trichotomy with leading constants:**
   - **Class III ($0 < \alpha < 1$):**
     $$\sigma_N^2(R) \sim C_{\mathrm{III}}(d,\alpha)\,\rho A\,R^{d-\alpha}, \qquad C_{\mathrm{III}}(d,\alpha) = s_1(1)\,\frac{\Gamma(1-\alpha)\,\Gamma\!\left(\frac{d+\alpha}{2}\right)}{2^{1-\alpha}\,\Gamma\!\left(1-\frac{\alpha}{2}\right)^2\,\Gamma\!\left(1+\frac{d-\alpha}{2}\right)}.$$
   - **Class II ($\alpha = 1$):**
     $$\sigma_N^2(R) \sim C_{\mathrm{II}}(d)\,\rho A\,R^{d-1}\ln R, \qquad C_{\mathrm{II}}(d) = \frac{s_1(1)}{\pi} = \frac{d\omega_d}{\pi}.$$
     Explicitly, $C_{\mathrm{II}}(1) = 2/\pi$, $C_{\mathrm{II}}(2) = 2$, $C_{\mathrm{II}}(3) = 4$, $C_{\mathrm{II}}(4) = 2\pi$, $C_{\mathrm{II}}(5) = 8\pi/3$.
   - **Class I ($\alpha > 1$, with $\int_0^\infty k^{-2} S(k)\,dk < \infty$):**
     $$\sigma_N^2(R) \sim \Lambda\,R^{d-1}, \qquad \Lambda = \frac{s_1(1)\,\rho}{\pi}\int_0^\infty \frac{S(k)}{k^2}\,dk > 0.$$
     In particular, no nontrivial isotropic point process with $S(k) = o(k)$ can grow slower than $R^{d-1}$ (surface-area floor).
3. **Exact excess spreadability prefactor, normalization, and complete monotonicity.** For a two-phase medium of phase-2 volume fraction $\phi \in (0, 1)$ and spectral density $\tilde{\chi}_V(k) \ge 0$ satisfying $\tilde{\chi}_V(k) \sim B |k\ell|^\alpha$ ($\alpha > -d$, $B > 0$), the excess spreadability (`arXiv:2311.06970v2` PDF Eq. (15))
   $$\mathcal{S}(\infty) - \mathcal{S}(t) = \frac{d\omega_d}{(2\pi)^d\phi}\int_0^\infty k^{d-1}\tilde{\chi}_V(k)\,e^{-k^2\mathcal{D}t}\,dk$$
   satisfies:
   - $\mathcal{S}(\infty) - \mathcal{S}(0) = 1 - \phi$ (Parseval sum rule, hence $\mathcal{S}(\infty) = 1 - \phi$);
   - Complete monotonicity: $(-1)^m \frac{d^m}{dt^m}[\mathcal{S}(\infty)-\mathcal{S}(t)] \ge 0$ for all $m \ge 0$, $t > 0$;
   - Exact long-time asymptotic **decay** (correcting the missing minus sign in `arXiv:2311.06970v2` p. 2 prose):
     $$\mathcal{S}(\infty) - \mathcal{S}(t) = \frac{d\omega_d B \ell^\alpha}{2(2\pi)^d\phi}\,\Gamma\!\left(\frac{d+\alpha}{2}\right)(\mathcal{D}t)^{-(d+\alpha)/2}\bigl(1 + o(1)\bigr) \quad (t \to \infty).$$

**Proof.**
*(1)* Substituting $\tilde{\alpha}_2(k; R) = 2^d \pi^{d/2} \Gamma(1+d/2) J_{d/2}(kR)^2 / k^d$ (`arXiv:1801.06924v1` PDF Eq. (58)) into $\sigma_N^2(R) = \rho v_1(R) (2\pi)^{-d} \int_{\mathbb{R}^d} S(k)\tilde{\alpha}_2(k;R)\,d\mathbf{k}$, converting to spherical coordinates $d\mathbf{k} = d\omega_d k^{d-1}\,dk$, cancelling $2^d\pi^{d/2}\Gamma(1+d/2)\omega_d/(2\pi)^d = 1$, and changing variable $u = kR$ gives part (1).

*(2)* Fix a small cutoff $k_0 > 0$ so $S(k) = A k^\alpha(1 + o(1))$ on $(0, k_0]$. The high-$k$ contribution $k > k_0$ obeys $u > k_0 R$, where $J_{d/2}(u)^2 = \frac{1}{\pi u}[1 - \sin(2u - d\pi/2)] + \mathcal{O}(u^{-2})$. Using Riemann–Lebesgue on the oscillatory part, the high-$k$ integral equals $\rho s_1(1) R^{d-1} \frac{1}{\pi}\int_{k_0}^\infty S(k) k^{-2}\,dk + o(R^{d-1}) = \mathcal{O}(R^{d-1})$. For the low-$k$ part $\rho s_1(1) A R^{d-\alpha} \int_0^{k_0 R} u^{\alpha-1} J_{d/2}(u)^2\,du$:
- If $0 < \alpha < 1$, the integral converges as $k_0 R \to \infty$ to the Weber–Schafheitlin integral $\int_0^\infty u^{\alpha-1} J_{d/2}(u)^2\,du = \frac{\Gamma(1-\alpha)\Gamma((d+\alpha)/2)}{2^{1-\alpha}\Gamma(1-\alpha/2)^2\Gamma(1+(d-\alpha)/2)}$, dominating $\mathcal{O}(R^{d-1})$.
- If $\alpha = 1$, $\int_1^{k_0 R} J_{d/2}(u)^2\,du = \frac{1}{\pi}\ln(k_0 R) + \mathcal{O}(1)$, giving $\frac{s_1(1)}{\pi}\rho A R^{d-1}\ln R + \mathcal{O}(R^{d-1})$.
- If $\alpha > 1$, $S(k)/k^2$ is integrable at $k = 0$, so replacing $J_{d/2}(kR)^2$ by its mean $(\pi kR)^{-1}$ and applying Riemann–Lebesgue to the oscillatory term yields $\Lambda R^{d-1} + o(R^{d-1})$. (Cross-checked against exact real-space $\Lambda = d c(d)/[2(d+1)]$ for step-$g_2$ at $\phi = 2^{-d}$ in `data/certificates.json`.)

*(3)* At $t = 0$, $(2\pi)^{-d}\int_{\mathbb{R}^d} \tilde{\chi}_V(\mathbf{k})\,d\mathbf{k} = \chi_V(0) = S_2(0) - \phi^2 = \phi(1-\phi)$, so dividing by $\phi$ gives $1 - \phi$. Differentiating under the integral sign gives $(-1)^m \frac{d^m}{dt^m}[\mathcal{S}(\infty)-\mathcal{S}(t)] = \frac{d\omega_d\mathcal{D}^m}{(2\pi)^d\phi}\int_0^\infty k^{d-1+2m}\tilde{\chi}_V(k)e^{-k^2\mathcal{D}t}\,dk \ge 0$ because $\tilde{\chi}_V(k) \ge 0$. For $t \to \infty$, Watson's lemma with substitution $s = k^2\mathcal{D}t$ ($dk = \frac{1}{2}(\mathcal{D}t)^{-1/2} s^{-1/2}\,ds$) yields $\int_0^\infty k^{d-1+\alpha} e^{-k^2\mathcal{D}t}\,dk = \frac{1}{2}\Gamma((d+\alpha)/2)(\mathcal{D}t)^{-(d+\alpha)/2}$. Certified at 80 dps in `data/certificates.json`. $\square$

---

## Theorem 3 (Rattler-Fraction Obstruction Theorem, Backbone–Rattler Covariance Bounds, and Log-Log Slope Bias)

**Statement.** Partition any statistically homogeneous packing $X = X_B \sqcup X_R$ into its strictly jammed backbone ($X_B$, fraction $1-p$) and rattlers ($X_R$, fraction $p \in (0, 1)$), so $\rho_B = (1-p)\rho$, $\rho_R = p\rho$. Define the partial and cross structure factors for $\mathbf{k} \neq 0$:
$$S_{BB}(\mathbf{k}) = \frac{\langle|\hat{\rho}_B(\mathbf{k})|^2\rangle}{N_B}, \qquad S_{RR}(\mathbf{k}) = \frac{\langle|\hat{\rho}_R(\mathbf{k})|^2\rangle}{N_R}, \qquad S_{BR}(\mathbf{k}) = \frac{\langle\hat{\rho}_B(\mathbf{k})\hat{\rho}_R(-\mathbf{k})\rangle}{\sqrt{N_B N_R}}$$
(and identically for single finite periodic configurations via Eq. (3) of `arXiv:2311.06970v2`). Then:

1. **Exact $2\times 2$ decomposition and PSD Cauchy–Schwarz envelope.** For every $\mathbf{k} \neq 0$, the matrix $\Sigma(\mathbf{k}) = \begin{pmatrix} S_{BB} & S_{BR} \\ S_{BR}^* & S_{RR} \end{pmatrix}$ is Hermitian positive semidefinite ($|S_{BR}|^2 \le S_{BB} S_{RR}$), and
   $$S_{\mathrm{tot}}(\mathbf{k}) = (1-p) S_{BB}(\mathbf{k}) + p S_{RR}(\mathbf{k}) + 2\sqrt{p(1-p)}\,\mathrm{Re}\,S_{BR}(\mathbf{k}).$$
   Consequently,
   $$\left(\sqrt{(1-p)S_{BB}(\mathbf{k})} - \sqrt{p S_{RR}(\mathbf{k})}\right)^2 \le S_{\mathrm{tot}}(\mathbf{k}) \le \left(\sqrt{(1-p)S_{BB}(\mathbf{k})} + \sqrt{p S_{RR}(\mathbf{k})}\right)^2.$$
2. **Hyperuniform-backbone obstruction.** If the backbone alone is hyperuniform ($S_{BB}(0) = 0$) and the rattlers have finite positive compressibility ($S_{RR}(0) > 0$), then $S_{BR}(0) = 0$ by PSD and **exactly**
   $$S_{\mathrm{tot}}(0) = p\,S_{RR}(0) > 0.$$
   Thus a packing with a hyperuniform backbone and non-hyperuniform rattlers cannot be hyperuniform.
3. **Hyperuniform-total compensation identity.** Conversely, if the *full* packing is hyperuniform ($S_{\mathrm{tot}}(0) = 0$) with $p \in (0,1)$, then **exactly**
   $$(1-p) S_{BB}(0) = p\,S_{RR}(0), \qquad \mathrm{Re}\,S_{BR}(0) = -\sqrt{p(1-p)}\,S_{RR}(0).$$
   In particular, either $S_{BB}(0) = S_{RR}(0) = 0$, or **both** the backbone and rattlers are strictly non-hyperuniform with perfect long-wavelength anti-correlation $r_{BR}(0) \equiv \mathrm{Re}\,S_{BR}(0)/\sqrt{S_{BB}(0)S_{RR}(0)} = -1$. This quantitatively explains Donev, Stillinger & Torquato (2005) (`arXiv:cond-mat/0506406v1`; `arXiv:1801.06924v1` p. 76): removing rattlers from a nearly hyperuniform MRJ packing exposes a much larger $S_{BB}(0) \approx \frac{p}{1-p} S_{RR}(0)$!
4. **Comparison with independent Bernoulli labelling (`arXiv:1801.06924v1` Eq. (277)).** If rattlers were selected by independent Bernoulli labelling with probability $p$ from an underlying hyperuniform configuration ($S_0(0)=0$), then $S_{BB}(0) = p$, $S_{RR}(0) = 1-p$, $S_{BR}(0) = -\sqrt{p(1-p)}$, $r_{BR}(0) = -1$, and $S_{\mathrm{tot}}(0) = 0$ identically — while an uncorrelated defect addition ($S_{BR}(0) = 0$) enforces $S_{\mathrm{tot}}(0) \ge p S_{RR}(0) > 0$.
5. **Finite-window triangle inequality & log-log exponent bias.** For any observation window $B_R$,
   $$\left|\sqrt{\sigma_B^2(R)} - \sqrt{\sigma_R^2(R)}\right| \le \sqrt{\sigma_{\mathrm{tot}}^2(R)} \le \sqrt{\sigma_B^2(R)} + \sqrt{\sigma_R^2(R)},$$
   with $\sigma_{\mathrm{tot}}^2(R) = \sigma_B^2(R) + \sigma_R^2(R) + 2\mathrm{Cov}(N_B(R), N_R(R))$. Moreover, if residual defects or unjamming induce a floor $S_{\mathrm{tot}}(k) = S_0 + B k^\alpha$ ($S_0, B, \alpha > 0$), the local logarithmic slope obeys
   $$\alpha_{\mathrm{eff}}(k) \equiv \frac{d\ln S_{\mathrm{tot}}(k)}{d\ln k} = \frac{\alpha}{1 + S_0/(B k^\alpha)} < \alpha,$$
   strictly biasing finite-window log-log fits downward (reaching $\alpha/2$ at the crossover wavenumber $k_* = (S_0/B)^{1/\alpha}$).

**Proof.**
*(1)* Write $\hat{\rho}_{\mathrm{tot}} = \hat{\rho}_B + \hat{\rho}_R$ and divide $\langle|\hat{\rho}_B + \hat{\rho}_R|^2\rangle$ by $N = N_B + N_R$, noting $N_B/N = 1-p$, $N_R/N = p$, $\sqrt{N_B N_R}/N = \sqrt{p(1-p)}$. Positive semidefiniteness of $\Sigma(\mathbf{k})$ holds because for every $(z_1, z_2) \in \mathbb{C}^2$, $(z_1^*, z_2^*)\Sigma (z_1, z_2)^T = \langle|z_1 N_B^{-1/2}\hat{\rho}_B + z_2 N_R^{-1/2}\hat{\rho}_R|^2\rangle \ge 0$, implying $\mathrm{Re}\,S_{BR} \in [-\sqrt{S_{BB}S_{RR}}, +\sqrt{S_{BB}S_{RR}}]$ and the stated envelope.
*(2)* Setting $S_{BB}(0) = 0$ forces $|S_{BR}(0)| \le 0$, so $S_{\mathrm{tot}}(0) = p S_{RR}(0)$.
*(3)* The lower bound $(\sqrt{(1-p)S_{BB}} - \sqrt{p S_{RR}})^2 \le S_{\mathrm{tot}}(0) = 0$ forces $\sqrt{(1-p)S_{BB}(0)} = \sqrt{p S_{RR}(0)}$, i.e. $(1-p)S_{BB}(0) = p S_{RR}(0)$, and substituting back into (1) gives $2\sqrt{p(1-p)}\,\mathrm{Re}\,S_{BR}(0) = -2p S_{RR}(0)$, hence $\mathrm{Re}\,S_{BR}(0) = -\sqrt{p(1-p)}\,S_{RR}(0)$ and $r_{BR}(0) = -1$ whenever $S_{RR}(0) > 0$.
*(4)* Direct substitution (verified to residual `0` in SymPy) gives $(1-p)p + p(1-p) - 2p(1-p) = 0$, while deleting rattlers leaves $S_{BB}(k) = p + (1-p)S_0(k)$ (`arXiv:1801.06924v1` PDF Eq. (277)).
*(5)* Minkowski/Cauchy–Schwarz applied to $N_{\mathrm{tot}}(R) = N_B(R) + N_R(R)$ gives the variance envelope, and differentiating $\ln(S_0 + B k^\alpha)$ w.r.t. $\ln k$ yields $\alpha_{\mathrm{eff}}(k)$ (verified in SymPy). $\square$

---

## Theorem 4 (Isostaticity via Farkas' Lemma and Overconstraint Obstruction for Local Swap Defects)

**Statement.** Consider a periodic packing of $N_B$ frictionless hard spheres in $\mathbb{R}^d$ (with rattlers removed) inside a deformable periodic cell $\mathbf{H}$ with $Z_B$ interparticle contacts. Let $\mathbf{A} \in \mathbb{R}^{Z_B \times n_{\mathrm{dof}}}$ be the linearized contact-opening matrix (with one particle fixed to remove global translations and symmetric strain $\mathbf{G} = \mathbf{G}^T$ excluding rigid rotations), so $n_{\mathrm{dof}} = d(N_B - 1) + d(d+1)/2$, and let $\mathbf{t}^T \mathbf{x} = -\mathrm{tr}(\mathbf{G}) \ge 0$ encode volume non-increase.

1. **Farkas strict-jamming characterization & minimal contact count.** The packing is strictly jammed to first order if and only if the homogeneous cone $\{\mathbf{x} \in \mathbb{R}^{n_{\mathrm{dof}}} : \mathbf{A}\mathbf{x} \ge 0,\; \mathbf{t}^T\mathbf{x} \ge 0\}$ equals $\{\mathbf{0}\}$. By Farkas' lemma (Gordan/Stiemke form), this holds if and only if $\mathrm{rank}(\mathbf{A}) = n_{\mathrm{dof}}$ **and** there exists a strictly positive self-stress $(\boldsymbol{\omega}, \lambda) \in \mathbb{R}_{>0}^{Z_B} \times \mathbb{R}_{>0}$ satisfying
   $$\mathbf{A}^T \boldsymbol{\omega} + \lambda\,\mathbf{t} = \mathbf{0}$$
   (positive contact tensions balancing an isotropic pressure $\lambda > 0$). Consequently, the minimal contact count for strict jamming is exact isostaticity (`arXiv:2311.06970v2` PDF Eq. (11)):
   $$Z_{\mathrm{iso}}(N_B) = d(N_B - 1) + \frac{d(d+1)}{2}, \qquad \bar{z}_{\mathrm{iso}}(N_B) = 2d - \frac{2d}{N_B} + \frac{d(d+1)}{N_B}.$$
2. **Exact overconstraint budget for independent local swap defects (`arXiv:2612.32237v1`).** Suppose a strictly jammed packing admits a lattice of separated swap sites where replacing a local filling of $n_1$ spheres by $n_2 < n_1$ spheres ($\Delta N = n_1 - n_2 > 0$) independently with probability $p \in (0, 1)$ removes $\Delta Z$ net contacts while keeping the packing strictly jammed. Then:
   - The resulting random packing is **non-hyperuniform** with $S(0) = (\Delta N)^2 p(1-p) / \langle N_{\mathrm{cell}}\rangle > 0$;
   - The swap necessarily removes $\Delta Z - d\Delta N$ **redundant** contacts from the host; in particular, in an exact isostatic host ($Z_B = Z_{\mathrm{iso}}(N_B)$, only $N_{\mathrm{ss}} = 1$ global pressure self-stress), no local defect with $\Delta Z > d\Delta N$ can preserve strict jamming (for the hcp swap in `arXiv:2612.32237v1`, $3\times 12 - 3 - 6 = 27$ contacts removed and $2$ spheres $= 6$ DOFs removed, requiring $21$ redundant contacts).

**Proof.**
*(1)* Let $\mathbf{M} = \begin{pmatrix}\mathbf{A} \\ \mathbf{t}^T\end{pmatrix} \in \mathbb{R}^{(Z_B+1)\times n_{\mathrm{dof}}}$. By Stiemke's theorem of the alternative, $\mathbf{M}\mathbf{x} \ge 0 \implies \mathbf{M}\mathbf{x} = 0$ iff $\exists \mathbf{y} > 0$ with $\mathbf{M}^T \mathbf{y} = 0$; combined with $\ker(\mathbf{M}) = \{0\}$ (and noting $\mathbf{M}^T\mathbf{y}=0$ with $y_{Z_B+1}=\lambda>0$ puts $\mathbf{t}$ in $\mathrm{row}(\mathbf{A})$, so $\mathrm{rank}(\mathbf{A}) = \mathrm{rank}(\mathbf{M}) = n_{\mathrm{dof}}$), strict first-order jamming holds iff $\mathrm{rank}(\mathbf{A}) = n_{\mathrm{dof}}$ and $\exists (\boldsymbol{\omega}, \lambda) > 0$ with $\mathbf{A}^T\boldsymbol{\omega} + \lambda\mathbf{t} = 0$. Since $\mathrm{rank}(\mathbf{A}) \le Z_B$, this forces $Z_B \ge n_{\mathrm{dof}} = d(N_B - 1) + d(d+1)/2$, with equality defining isostaticity (mean coordination $2Z_{\mathrm{iso}}/N_B$ verified in SymPy).
*(2)* Independent Bernoulli choice at each of $K$ macrocells shifts cell particle count by $-\Delta N\,\xi_m$ ($\xi_m \sim \mathrm{Bernoulli}(p)$), giving $\mathrm{Var}(N_{\mathrm{tot}}) = K (\Delta N)^2 p(1-p)$ and $\mathbb{E}[N_{\mathrm{tot}}] = K\langle N_{\mathrm{cell}}\rangle$, hence $S(0) = (\Delta N)^2 p(1-p)/\langle N_{\mathrm{cell}}\rangle > 0$. Removing $\Delta N$ spheres reduces $n_{\mathrm{dof}}$ by $d\Delta N$ while removing $\Delta Z$ rows of $\mathbf{A}$; preserving $\mathrm{rank}(\mathbf{A}') \ge n_{\mathrm{dof}} - d\Delta N$ requires the host to possess at least $\Delta Z - d\Delta N$ excess (redundant) contacts above isostaticity. $\square$

---

## Theorem 5 (Exact 1D Perturbed-Lattice and Vacancy Benchmarks Across All Hyperuniformity Classes)

In $d = 1$ on the unit lattice $x_n = n + \delta_n$ ($n = 0, \dots, N-1$, periodic box $L = N$):

1. **Independent i.i.d. perturbations** with characteristic function $\hat{f}(k) = \mathbb{E}[e^{-ik\delta}]$ obey $S(k) = 1 - |\hat{f}(k)|^2$ for $0 < k < 2\pi$ (`arXiv:1801.06924v1` PDF Eq. (279)):
   - **Gaussian** $\delta \sim \mathcal{N}(0, \sigma^2)$: $S(k) = 1 - e^{-\sigma^2 k^2} = \sigma^2 k^2 + \mathcal{O}(k^4)$ (**Class I**, $\alpha = 2$).
   - **Cauchy** $f(u) = \frac{\gamma}{\pi(u^2+\gamma^2)}$: $\hat{f}(k) = e^{-\gamma|k|}$, so $S(k) = 1 - e^{-2\gamma|k|} = 2\gamma|k| + \mathcal{O}(k^2)$ (**Class II**, $\alpha = 1$ exact!).
2. **Independent Bernoulli vacancies** of fraction $p \in (0, 1)$ obey $S(k) = p$ for all $0 < k < 2\pi$ (**non-hyperuniform**, $S(0) = p > 0$, `arXiv:1801.06924v1` PDF Eq. (277)).

*Proof:* Direct evaluation of $\mathbb{E}\!\left[N^{-1}\sum_{j,l} e^{-ik(j-l)} e^{-ik(\delta_j - \delta_l)}\right] = 1 + |\hat{f}(k)|^2\left(\frac{1}{N}\left|\sum_j e^{-ikj}\right|^2 - 1\right) = 1 - |\hat{f}(k)|^2$ for all nonzero $k = 2\pi m/N$ with $1 \le m \le N-1$. For vacancies, $\mathbb{E}[N_{\mathrm{kept}}] = (1-p)N$, $\mathrm{Var}(\hat{\rho}(k)) = p(1-p)N$ for $0 < k < 2\pi$, giving $S(k) = p$. $\square$

---

## Theorem 6 (Finite-Size Wavenumber Cutoff and Window-Wrap Bounds)

For a periodic cell of volume $V_F = L^d$ containing $N = \rho L^d$ particles:

1. The smallest accessible nonzero wavenumber is $k_{\min} = \frac{2\pi}{L} = 2\pi(\rho/N)^{1/d}$. Under the power law $S(k) = S_0(N) + B k^\alpha$ with defect/unjamming floor $S_0(N) > 0$, avoiding a factor-$>2$ downward bias in $\alpha_{\mathrm{eff}}(k_{\min})$ (Theorem 3(5)) requires $B k_{\min}^\alpha > S_0(N)$, i.e. $S_0(N) < B\,(2\pi)^\alpha (\rho/N)^{\alpha/d}$ — which becomes increasingly stringent as $N$ grows for fixed $S_0 > 0$ (explaining the apparent upward bend of $S(k)$ at the lowest $k$ for large $N$ in `arXiv:2311.06970v2` Figs. 2(b), 4(b), and 8(b)!).
2. In real space, a spherical window of radius $R$ stays strictly inside the fundamental cell (avoiding periodic self-overlap of the intersection volume $\alpha_2(r; R)$, whose support is $[0, 2R]$) only for $R < h_{\min}/2$, where $h_{\min} = \min_a \|\mathrm{row}_a(\mathbf{H}^{-1})\|^{-1}$ is the minimum perpendicular slab height. For $R$ approaching $L/2$ in a hypercubic box, $\sigma_N^2(R)$ is depressed by finite-box particle-number conservation ($\mathrm{Var}(N_{\mathrm{box}}) = 0$ identically), so we enforce $R \le 0.36\,h_{\min}$ in `cpp/mrj_jam.cpp`.

---

## Primary-Source Audit & Verified Catches (`arXiv:1801.06924v1`, `arXiv:2311.06970v2`, `arXiv:2612.32237v1`)

All PDF-printed equation numbers and text values were inspected both via extracted text and **direct rendered PNG images** of the PDF pages (which notably prevented a false-positive erratum claim on `arXiv:1801.06924v1` Eq. (90), where Ghostscript `txtwrite` dropped the superscript `2` on `d^2`, whereas the rendered page 25 confirms $d^2$ is correctly printed!). Every audit item in `data/certificates.json` is strictly split into `checked_by_calculation` (`9` items) vs. `manual_reading_only` (`6` items), with **zero hardcoded `verified`/`confirmed` booleans**.

### Five visually & computationally confirmed catches in `arXiv:2311.06970v2` (Maher, Jiao & Torquato, *Phys. Rev. E* **108**, 064602 (2023))

1. **Missing minus sign in excess spreadability scaling (p. 2 Introduction vs. p. 5 PDF Eq. (18)):** Introduction prose prints $\mathcal{S}(\infty) - \mathcal{S}(t) \sim t^{(d+\alpha)/2}$ (divergent growth) instead of the decaying power law $\mathcal{S}(\infty) - \mathcal{S}(t) \sim 1/t^{(d+\alpha)/2}$ in PDF Eq. (18) (Theorem 2(3)).
2. **Wrong pair-correlation decay exponent for $d = 5, \alpha = 3$ (p. 9 Sec. V.B, right column):** Literally prints $|h(r)| \sim 1/r^6$. By `arXiv:1801.06924v1` PDF Eqs. (98)–(99) (Theorem 1(3)), $S(k) \sim |k|^3$ in $d = 5$ gives $|h(r)| \sim 1/r^{d+\alpha} = 1/r^8$ (exponent error of $2$) with a **positive** tail ($-C_1(3,5) = +1.16105524\ldots > 0$).
3. **Factor-of-10 uncertainty typos (p. 2 Intro & p. 10 Sec. VI Discussion vs. p. 10 Table I):** Table I prints `0.973±0.020`, `1.946±0.013`, `2.926±0.012`. Introduction (p. 2) prints `2.926±0.12` for $d = 5$ (`10×`), and Discussion (p. 10) prints `0.973±0.20, 1.946±0.13, 2.926±0.12` (all three `10×` too large!).
4. **Fig. 5(b) caption vs. inset legend and Table I (p. 10):** The caption prints `α = 0.97, 1.95, 2.8 respectively`, whereas the inset legend drawn inside Fig. 5(b) itself reads `α = 2.92` and Table I reports `2.926±0.012`.
5. **Sec. III termination-criterion sign wording (p. 5, right column):** Prints *"when the packing fraction $\phi$ decreases less than $10^{-15}$ over the course of two LP steps"*; in adaptive-shrinking-cell TJ LP, cell volume decreases while $\phi$ **increases**.
