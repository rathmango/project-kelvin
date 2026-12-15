# Spec S20v2 — Unconditional `[P]` Computer-Assisted Proof of Curved Weaire–Phelan (`A15`) Equilibrium, Regularity, Embeddedness, Area Enclosure & Fixed-Period Coupled-$H^1$ Stability via Two-Norm Graded-Gårding Contraction and Pure-Analytic $A_{1g}$ Inverse

- **Status:** SEALED PRE-REGISTRATION (Successor to sealed `docs/specs/S20_certified_curved_a15_theorem.md`, which remains untouched; committed prior to writing or executing any `Gate 20A-2` or `Gate 20B` interval-certification implementation)
- **Branch:** `research/cycle6` (following unconditional `[P]` closure of `Spec S19` curved BCC Kelvin at commit `4554def`, Audits V9 + V9b, and Gate 20A-1 surrogate + 106-bit `dd_iv_core.h` core at commit `22cc806`)
- **Scientific Lineage:** Preserves the exact `[P]` target theorems and evidence standard of `Spec S20`, incorporating the rigorous architectural breakthroughs of Rounds D13–D18 blind cross-family abduction (`docs/debates/D13_decision_summary.md` through `docs/debates/D18_decision_summary.md`), the stabilized 3-ring bounding-rectangle surrogate `A15_RECT48_Y3REG` (`experiments/results/D18_p3a_y3_regularized_rect_surrogate.json`), and the pre-seal zero-placeholder explicit analytic constant and direct $A_{1g}$ spectrum audits (`experiments/results/S20v2_explicit_analytic_constants_audit.json`, `experiments/results/S20v2_a1g_spectrum_check_on_rect48.json`).
- **Pinned Deterministic Surrogate Artifact:** `structures/certificates/s20v2_a15_rect48_y3reg_surrogate.json` (`surrogate_id = A15_RECT48_Y3REG`, 4-limb IEEE-754 hex quad-double coefficients, file SHA-256 `939d10af763d04fef49ff9c1b53ee2f033e8602c091069dff6e02dd1dc6375b4`).
- **Evidence Target:** Unconditional `[P]` — zero unverified floating-point assumptions, zero black-box elliptic regularity constants (no unquantified Agmon–Douglis–Nirenberg or Lions–Magenes constants), zero annulus Green witnesses (`M_ann = 0, c_proj = 1` identically), zero black-box quadrature without explicit Taylor/truncation remainders, zero `libm` trust in interval cores, verified directed rounding across every serialization boundary, independently audited by the persistent unexposed `L3` verifier in **Audit V10**.

---

## 1. Target Theorems (`[P]`)

Let $\mathbb{T}^3 = (\mathbb{R}/2\mathbb{Z})^3$ be the cubic 3-torus of volume $V(\mathbb{T}^3) = 8$, carrying the crystallographic symmetry group $G_{A15} = Pm\bar{3}n / (2\mathbb{Z})^3 \cong O_h$ (order $48$).

### Theorem 20A (Curved Equal-Volume `A15` Equilibrium, Regularity, Global Embeddedness & Certified Area Separation from Curved BCC Kelvin)
There exists a unique (locally within the certified intersection $S = B_{X_3}(\bar{U}, r_3) \cap B_{X_4}(\bar{U}, R_4)$) $G_{A15}$-symmetric, globally embedded, space-filling Plateau foam $\Sigma^* \subset \mathbb{T}^3$ partitioning $\mathbb{T}^3$ into $N = 8$ equal-volume cells ($2\times Z_{12}$ at Wyckoff $2a$, $6\times Z_{14}$ at Wyckoff $6d$, $V_1 = \dots = V_8 = 1$) consisting of:
1. $24$ curved constant-mean-curvature $Z_{12}$–$Z_{14}$ pentagons with $2H_1^* = \Delta p^* \in [\Delta p_{\mathrm{lo}}, \Delta p_{\mathrm{hi}}] \subset (0.165, 0.168)$,
2. $24$ curved minimal ($H_2^* \equiv 0$) $Z_{14}$–$Z_{14}$ pentagons, and
3. $6$ flat planar ($H_3^* \equiv 0$, $|A_3^*|^2 \equiv 0$) $Z_{14}$–$Z_{14}$ mirror hexagons,

meeting smoothly at $120^\circ$ along $92$ real-analytic Plateau triple curves ($4$ $O_h$-orbits: `48`, `12`, `24`, `8`) and at tetrahedral Maraldi angle $\theta_0 = \arccos(-1/3)$ along $46$ $K_4$ vertices ($3$ $O_h$-orbits: `24k`, `16i`, `6d`), satisfying:
- **(Corner Regularity & Exact Log-Free Jet):** In exact local $K_4$ tangent-cone coordinates ($\nu = 0, 1$ absorbed identically), $\Sigma^*$ admits the exact log-free asymptotic expansion
  $$u_f^*(r, \theta) = c_{v, \nu_2}^* r^{\nu_2} \phi_{v,\nu_2}(\theta) + \Delta p^* r^2 \phi_{v,2}(\theta) + \big(c_{v, \nu_3}^* \phi_{v,\nu_3}^{\mathrm{hom}}(\theta) + (c_{v,\nu_2}^*)^2 \phi_{v,\nu_3}^{\mathrm{quad}}(\theta)\big) r^{\nu_3} + \Delta p^*\, c_{v,\nu_2}^* r^{\nu_2+1} \phi_{v,\nu_2+1}^{\mathrm{part}}(\theta) + w_{v,\mathrm{rem}}^*(r,\theta)$$
  with exact $C_3$ extinction $c_{16i, \nu_2}^* \equiv 0$, exact $D_{2d}$ extinction $c_{6d, \nu_3}^* \equiv 0$, $\nu_2 = \pi/\theta_0 \approx 1.64426777$, $\nu_3 = 2\nu_2 - 1 \approx 2.28853554$, and $w_{v,\mathrm{rem}}^* \in H^4_\gamma(\mathrm{cyl}) \hookrightarrow C^2_\gamma$ at $\gamma = 2.75$, yielding explicit certified finite corner constants $(C_q^{\mathrm{ub}}, C_A^{\mathrm{ub}})$ inside $r \le R_0$ and uniform $C^2$ surrogate bridge tolerances $(\varepsilon_G, \varepsilon_J, \varepsilon_A, \varepsilon_\kappa, \varepsilon_{h_0'})$ on $r \ge R_0$.
- **(Global Embeddedness `(E1)–(E4)`):** Every face is a smooth embedded open disk, all incident triples/vertices are locally embedded with strict ordered-sector separation, all non-incident compact patches and periodic images are strictly disjoint in $\mathbb{T}^3$, and the periodic cell complex partitions $\mathbb{T}^3$ with exact degree $1$ and unit cell volumes $V_b^* = 1$ ($b = 1, \dots, 8$).
- **(Certified Normalized Surface Area Enclosure & Rigorous Separation from Curved BCC Kelvin):** Under shared-face normalization $S_{\mathrm{cell}}^* = 2 A_{\mathrm{shared}}^* / 8$ (counting every Plateau interface once in $A_{\mathrm{shared}}^*$),
  $$S_{\mathrm{cell}}^* \in [S_{\mathrm{lo}}^*, S_{\mathrm{hi}}^*], \qquad S_{\mathrm{hi}}^* - S_{\mathrm{lo}}^* \le 10^{-5},$$
  establishing unconditionally $S_{\mathrm{hi}}^* < 5.30627602005238312389915 \le S_{\mathrm{cell}}^*(\mathrm{Kelvin}_{\mathrm{curved}})$ (`Spec S19` lower bound).

### Theorem 20B (Fixed-Period Continuous Coupled-$H^1$ Volume-Constrained Stability of Curved `A15`)
On the certified curved `A15` equilibrium $\Sigma^*$ from Theorem 20A, let $\mathcal{Q}_{\Sigma^*}(u, u)$ be the exact continuous coupled-$H^1$ HMRR second variation of surface area over all periodic normal perturbations $u \in H^1_{\mathrm{coup}}(\Sigma^*)$ (satisfying $\sum_{f \ni e} \sigma_{f,e} u_f = 0$ on all $92$ triple curves, with **no** symmetry restriction on $u$) subject to all $7$ independent linearized zero-sum cell-volume constraints $C_{\Sigma^*} u = 0 \in \mathbb{R}^7$. Then modulo the $3$-dimensional space of rigid translations $T_{1u} = \operatorname{span}\{N^* \cdot e_\alpha : \alpha = 1,2,3\} \subset \ker C_{\Sigma^*}$:
$$\lambda_4(\mathrm{A15}, \mathbb{T}^3) := \inf_{\substack{u \in H^1_{\mathrm{coup}}(\Sigma^*) \setminus \{0\} \\ C_{\Sigma^*} u = 0,\; u \perp_{L^2} T_{1u}}} \frac{\mathcal{Q}_{\Sigma^*}(u, u)}{\|u\|_{L^2(\Sigma^*)}^2} \;\ge\; \mu_{\mathrm{cert}} \;\ge\; 2.0 \;>\; 0.$$

---

## 2. Exact Functional Spaces, Fixed-Domain Pullback Chart & Equilibrated Norms

### 2.1 Reference Complex $\bar{\Sigma}$ (`A15_RECT48_Y3REG`)
The explicit reference complex $\bar{\Sigma}$ is encoded bit-exactly in `structures/certificates/s20v2_a15_rect48_y3reg_surrogate.json`:
- $2$ symmetry-reduced curved half-faces $F_1^+$ (CMC $Z_{12}$–$Z_{14}$, even in $v$ across mirror $v = 0$) and $F_2^+$ (minimal $Z_{14}$–$Z_{14}$, odd across $C_2'$ symmetry on $v = 0$ and vanishing on the straight $C_3$ axis $u = 0$), plus the flat planar mirror hexagon $F_3$ on the coordinate mirror planes.
- **Locked $K_4$ Corner Jet + 3-Ring Log-Polar $C^{4,1}$ POU + Bounding-Rectangle Chebyshev Bulk:**
  - `n_rings = 3` radial log-polar rings on $[r_{\mathrm{core}}, r_{\mathrm{out}}] = [2\times 10^{-4}, 0.065]$ (`pr_list = [13, 14, 15]`, `pth_off_list = [17, 21, 25]`, `pth_mir_list = [11, 13, 16]`, `delta_frac = 0.25`, `r_pow = 8`, `k_herm = 7`),
  - Pole-free degree-1 affine bounding-rectangle Chebyshev bulk (`p_bulk = 48`, `f1_rect: u_mid=-0.056, u_rad=0.390, v_rad=0.415`; `f2_rect: u_mid=0.354, u_rad=0.356, v_rad=0.335`),
  - Top-6 high-$\nu$ corner modes ($\nu \ge 6.577$) frozen at converged `deg_40` values; $Y_3$-regularized solve yielding smooth monotone coefficient decay (`max|c1_bulk| = 2.233`, `max|c2_bulk| = 0.1142`, zero exterior oscillatory ringing).

### 2.2 Fixed-Domain Pullback Chart (`Chart C_pull_full`) & Continuum Unknowns
Fix the reference planar half-domains $\Omega_1, \Omega_2$ of $\bar{\Sigma}$ and parameterize perturbations $z = (s, w_1, w_2)$ by:
- $10$ physical/singular continuum scalars $s \in \mathbb{R}^{10}$:
  - $5$ $K_4$ tangent-cone frame scalars $(a_k, b_k, s_i, \omega_{24k}, \omega_{16i})$,
  - $1$ CMC pressure jump $\Delta p$,
  - $4$ symmetry-allowed homogeneous singular jet amplitudes $(c_{24k,\nu_2}, c_{6d,\nu_2}, c_{24k,\nu_3}, c_{16i,\nu_3})$ (all remaining $O(r^2)$, $O(r^{\nu_3})$ quadratic, and $O(r^{\nu_2+1})$ terms slaved algebraically — zero excess DOFs).
- Smooth fixed-domain pullback diffeomorphisms $\Psi_{f, s} : \Omega_f \to \Omega_f(s)$ ($f = 1, 2$, $\Psi_{f, 0} = \mathrm{id}$, explicitly polynomial in $s$ and smooth on $\overline{\Omega}_f$) mapping the moving domain boundaries to the fixed reference domains $\Omega_f$, together with two remainder fields $w_f \in H^m_\gamma(\Omega_f)$.

### 2.3 Kondratiev Hilbert Spaces $X_3, X_4$ and Equilibrated Target Spaces $Y_3, Y_4$
Fix $R_0 = 0.14$, $\gamma = 2.75$, scalar weight $\omega = 100.0$, and radial corner weight $\rho(x) = \min(1, r_{\mathrm{corner}}(x)/R_0)$ (with $r_{\mathrm{corner}}(x)$ the Euclidean distance to the nearest $K_4$ corner of $\Omega_f$).
- **Domain Hilbert Spaces $X_m$ ($m \in \{3, 4\}$):**
  $$\|(s, w_1, w_2)\|_{X_m}^2 := \omega^2 \|s\|_2^2 + \sum_{f=1}^2 \sum_{k=0}^m \int_{\Omega_f} \rho^{2(k - 1 - \gamma)} R_0^{2(k - 1)} |D^k w_f|^2\,dA.$$
  Because $X_4$ is a Hilbert space continuously embedded in $X_3$, every closed ball $B_{X_4}(0, R_4)$ is weakly compact in $X_4$ and therefore **closed in the $X_3$ norm**.
- **Equilibrated Target Hilbert Spaces $Y_m$ ($m \in \{3, 4\}$):**
  Fix the exact equilibration weights:
  $$w_{\mathrm{vol}} = 20.0 \quad (\text{scalar volume } V_{Z_{12}} - 1), \qquad w_{\mathrm{dir}} = 6.0 \quad (k_b = 0 \text{ boundary channels } e_8, \mathrm{inc}_{48}),$$
  and unit weight $1.0$ on all interior PDE channels ($F_1^+, F_2^+$) and $k_b = 1$ boundary angle/Neumann channels ($e_{12}, e_{24}, \mathrm{ang}_{48,x}, \mathrm{ang}_{48,y}, \mathrm{ang}_{48,z}$):
  $$\|F\|_{Y_m}^2 := w_{\mathrm{vol}}^2 |V_{Z_{12}} - 1|^2 + \sum_{f=1}^2 \sum_{j=0}^{m-2} \int_{\Omega_f} \rho^{2(j + 1 - \gamma)} R_0^{2(j + 1)} |D^j F_{\mathrm{int},f}|^2\,dA + \sum_{b \in \mathcal{E}} w_b^2 \|F_b\|_{H^{m - k_b - 1/2}_{\gamma - k_b}(e_b)}^2,$$
  where $w_b = w_{\mathrm{dir}} = 6.0$ for $b \in \{e_8, \mathrm{inc}_{48}\}$ ($k_b = 0$) and $w_b = 1.0$ for $b \in \{e_{12}, e_{24}, \mathrm{ang}_{48,x/y/z}\}$ ($k_b = 1$). Every half-integer trace norm $\|g\|_{H^{j+1/2}}$ is rigorously upper-bounded by integer Sobolev interpolation $\|g\|_{H^{j+1/2}} \le \sqrt{2}\, \|g\|_{H^j}^{1/2}\|g\|_{H^{j+1}}^{1/2} \le \sqrt{2}\, \|g\|_{H^{j+1}}$ (evaluated identically in both the residual enclosure $Y_0^{(m)}$ and the inverse/Lipschitz bounds $K_3, K_{4,\mathrm{high}}, L_{33}, L_{\mathrm{tame}}, L_{33}^{(4)}$!).

---

## 3. Zero-Placeholder Proof Architecture

### Part 1A — Pure-Analytic $A_{1g}$ Continuum Inverse $K_3$ (`M_ann = 0, c_proj = 1.0` Identically)
Every single constant in $\|L_0^{-1}\|_{Y_3 \to X_3} \le K_3$ is proved from elementary first-principles identities and interval-certified directly on `A15_RECT48_Y3REG` — **zero annulus Green witnesses, zero adjoint PDEs, zero black-box elliptic regularity constants**:

1. **Certified $A_{1g}$ Coercivity ($\lambda_1, \alpha_1$) via `FE_UPWARD` Sylvester Inertia (`Gate 20A-2B`):**
   - Assemble the exact $1/48$-size $O_h$-symmetric ($A_{1g}$) coupled $P_1^{\mathrm{CR}}$ second-variation matrix of $\mathcal{Q}_{\bar{\Sigma}}(u, u) = \sum_f \int_{F_f} (|\nabla u|^2 - |A|^2 u^2)\,dA - \sum_e \int_e \sum_{i=1}^3 q_i \tilde{u}_i^2\,ds$ with the exact first-principles signed HMRR Robin weights $q_i = (\kappa_{i+1} - \kappa_{i-1})/\sqrt{3}$ (cyclic frame $\tau \times \eta_i = +\tilde{N}_i$, $\sum \tilde{N}_i = 0$, subtracted in $\mathcal{Q}$), dual Hardy vertex caps, and linearized $Z_{12}$ volume constraint.
   - Certify via hardware `FE_UPWARD` Rump congruence–Gershgorin Sylvester inertia (`interval_ldlt.c`) that for all $u \in H^1_{\mathrm{coup}, A_{1g}}(\bar{\Sigma})$ with $C_{\bar{\Sigma}} u = 0$:
     $$\mathcal{Q}_{\bar{\Sigma}}(u, u) \ge \lambda_{1,\mathrm{cert}} \|u\|_{L^2(\bar{\Sigma})}^2, \qquad \mathcal{Q}_{\bar{\Sigma}}(u, u) \ge \alpha_{1,\mathrm{cert}} \|u\|_{H^1(\bar{\Sigma})}^2,$$
     targeting $\lambda_{1,\mathrm{cert}} \ge 25.0$ and $\alpha_{1,\mathrm{cert}} \ge 0.80$ (pre-seal diagnostic on `RECT48_Y3REG`: $\lambda_1 = 33.15$, $\alpha_1 = 0.9307$).
2. **Explicit Volume Bump $\phi_0$ & Disjoint-Face Angular-Collar Lift $u_{\mathrm{lift}}$:**
   - **Volume Bump $\phi_0$:** Explicit $C_c^{3,1}$ radial bump $\phi_0(u, v) = c_0 (1 - ((u+0.04)^2 + v^2)/0.22^2)_+^4$ supported strictly in $\operatorname{int}(F_1^+) \setminus \bigcup_{c=0}^2 B_{R_0}(V_c)$ (even in $v$, clearance $\ge 0.0413$, normalized to $C_{\bar{\Sigma}}(\phi_0) = 1$). Interval-certify $\|\phi_0\|_{L^2}$, $\|\nabla\phi_0\|_{L^2}$, $\|L_0\phi_0\|_{L^2}$, $\|\phi_0\|_{X_3}$, and $\beta_{\mathrm{vol}} \ge 1/\|\phi_0\|_{H^1} > 0$.
   - **Dirichlet/Incidence Lift $u_{\mathrm{lift}}$:** Explicit quintic Hermite angular-collar extension $\eta(d / h(r)) g(s)$ with $\eta(t) = 1 - 10t^3 + 15t^4 - 6t^5$, $h(r) = \min(h_0, c_{\mathrm{ang}} r)$ ($h_0 = 0.09$, $c_{\mathrm{ang}} = 0.65$), lifting $e_8$ strictly onto $F_2^+$ and $\mathrm{inc}_{48}$ strictly onto $F_1^+$ (disjoint faces!). Interval-certify exact $R_0 \|L_0 u_{\mathrm{lift}}\|_{L^2} / (w_{\mathrm{dir}} \|g_D\|_{Y_3})$ and $\|u_{\mathrm{lift}}\|_{X_3} / (w_{\mathrm{dir}} \|g_D\|_{Y_3})$.
   - Together with Step 1 and the exact 1D strip trace $1/\delta_s$ ($\delta_s \ge 0.0938$) on Neumann/Robin channels, Brezzi's theorem immediately gives explicit $(B_0^{\mathrm{dim}}, B_1^{\mathrm{dim}})$ with **zero Green witnesses**.
3. **Elementary Curved Reilly–Grisvard $H^2$ & Fermi-Tangential + Algebraic-Normal $H^3$ Bootstrap (Zero Black-Box ADN Constants):**
   - **Global $H^2$ (`B2_dim`):** Intrinsic Riemannian Reilly–Grisvard identity retaining geodesic curvature $\kappa_g$, Gaussian curvature $K$, and curved Robin terms $q_b, q_b'$ with exact 1D strip trace $1/\delta_s$, yielding an explicit elementary bound on $B_2^{\mathrm{dim}}$ directly from interval-certified surface geometry bounds on `A15_RECT48_Y3REG`.
   - **Bulk $H^3$ (`B3_dim` on $r \ge f_c R_0$):** Apply the **exact same curved Reilly–Grisvard $H^2$ inequality** to smooth Fermi-tangential derivatives $T((1 - \chi_3) u)$ (where all $5$ pentagon edges are strictly vertex-disconnected smooth compact arcs with zero endpoint terms, using the exact verified Zolotarev optimal $C^{2,1}$ radial cutoff with $(S_1, S_2, S_3) = (2, 8, 32)$), and recover the pure normal third derivative $\partial_\rho^3 u$ **algebraically** from $\partial_\rho (L_0 u) = \partial_\rho f$. Every constant is elementary and interval-certified (replacing the pre-seal `C_ELL` parameter by an explicit certified constant).
4. **Exact 1D Mellin–Plancherel Cone Inverse & Scalar Coupling Matrix:**
   - On the corner piece $\chi_v u$ ($r \le R_0$), apply the exact closed-form 1D Mellin–Plancherel constant $C_{\mathrm{lap},3}(\gamma = 2.75) = 5.6510$ on the spherical quantum graph $\Gamma_{K_4}$ (achieved at $\xi = 0$) and absorb the curved small-ball perturbation by direct Neumann series $(1 - \theta_3)^{-1}$ with interval-certified $\theta_3 < 1/2$.
   - Recover the $10$ continuum scalars $\delta s \in \mathbb{R}^{10}$ via the exact Green-functional pairing against dual harmonic cone modes, interval-certifying the inverse of the $10\times 10$ scalar coupling matrix (`|A_{\mathrm{scal}}^{-1}|`), closing the certified global bound $\|L_0^{-1}\|_{Y_3 \to X_3} \le K_3 < \infty$.

### Part 1B — Graded Gårding $X_3 \to X_4$ Decoupling & Two-Norm Contraction (`Gate 20A-2C`)
Apply the smooth frozen-$L_0$ $X_4$ elliptic estimate directly to $L_0 z = g$ (putting the entire nonlinear residual on the RHS — never placing rough $u$-dependent coefficients on the LHS!):
$$\|z\|_{X_4} \le K_{4,\mathrm{high}} \|L_0 z\|_{Y_4} + K_{4,\mathrm{mid}} \|L_0 z\|_{Y_3} + C_{4,3} \|z\|_{X_3},$$
using ONE $C^{3,1}$ radial cutoff $\chi_v(r)$ on $[f_d R_0, R_0]$ (where every negative power of $R_0$ and $f_d$ cancels identically in the cylindrical commutator $[L_0, \chi_v] z$!), with:
- $K_{4,\mathrm{high}} = \frac{C_{\mathrm{lap},4}}{1 - \theta_4} + C_{\mathrm{bulk},4} f_d^{-(3 - \gamma)}$, where $C_{\mathrm{bulk},4}$ is proved explicitly by **one further Fermi-tangential Reilly–Grisvard step on $T^2((1-\chi_v)z)$ + algebraic normal PDE recovery of $\partial_\rho^4 z$** (zero black-box ADN constant!).
- **Zero-Placeholder Explicit Nonlinear Constants (`L_33, L_tame, L_33^(4), L_quad4`):** Derived in interval arithmetic directly from:
  1. 3-line sector-averaging $H^2 \hookrightarrow L^\infty$ embedding ($\Theta_{\min} = \theta_0 / 2$, $\ell = R_0$),
  2. Exact 2-triangle affine Ladyzhenskaya $H^1 \hookrightarrow L^4$ inequality on $\Omega_1, \Omega_2$,
  3. 3-line Slobodeckij $H^{3/2}$ trace-algebra inequality on all edge orbits (including the matched $w_{\mathrm{dir}} = 6.0$ weight on `inc48`, exact linearity $D^2 F_{e_8} \equiv 0$, and matched $w_{\mathrm{vol}} = 20.0$ moving-domain pullback term on $V_{Z_{12}}$),
  4. Exact interval-enclosure bounds on tensor derivatives of mean curvature $2H(p, H) = A(p):H$, unit normal $N(p)$, and fixed-domain pullback $\Psi_{f,s}$ over $|p| \le p_{\max}$ and $|s| \le r_3 / \omega$.
  Because $2H(p, H)$, $N(p)$, $\mathrm{inc}_{48}$, and $V_{Z_{12}}$ are **quasilinear** in top derivatives, the $Y_4$ remainder $R_{\mathrm{rem}}(z) = F(z) - F(0) - L_0 z$ is strictly **Moser-tame linear** in $\|z\|_{X_4}$:
  $$\|R_{\mathrm{rem}}(z)\|_{Y_4} \le \frac{1}{2} L_{\mathrm{tame}} \|z\|_{X_3} \|z\|_{X_4} + \frac{1}{2} L_{\mathrm{quad4}} \|z\|_{X_3}^2 \|z\|_{X_4} + \frac{1}{2} L_{33}^{(4)} \|z\|_{X_3}^2.$$
- **Two-Norm Contraction Closure on $S = B_{X_3}(0, r_3) \cap B_{X_4}(0, R_4)$:**
  1. **Stage 1 ($X_3$ Banach Contraction):** Certify $q_3 := 2 K_3^2 Y_0^{(3)} L_{33} < 1$ and $r_3 := \frac{1 - \sqrt{1 - q_3}}{K_3 L_{33}}$ (strict contraction rate $\kappa_3 = 1 - \sqrt{1 - q_3} < 1$, and $\|L_0 T(z)\|_{Y_3} \le r_3 / K_3$).
  2. **Stage 2 ($X_4$-Bounded Hilbert Weak-Compactness Invariance):** Certify $\eta_{4,\mathrm{high}} := \frac{1}{2} K_{4,\mathrm{high}} (L_{\mathrm{tame}} r_3 + L_{\mathrm{quad4}} r_3^2) < 1$ and finite
     $$R_4 := \frac{K_{4,\mathrm{high}} \big(Y_0^{(4)} + \frac{1}{2} L_{33}^{(4)} r_3^2\big) + K_{4,\mathrm{mid}} (r_3 / K_3) + C_{4,3} r_3}{1 - \eta_{4,\mathrm{high}}} < \infty.$$
  Then $T(z) = z - L_0^{-1} F(z)$ maps $S = B_{X_3}(0, r_3) \cap B_{X_4}(0, R_4)$ into itself and is a strict contraction in $\|\cdot\|_{X_3}$ on the $X_3$-complete set $S$, proving existence and uniqueness of $z^* \in S$ with $F(z^*) = 0$.
- **Downstream Theorem 20A Observables:** Interval-certify:
  - Normalized surface area enclosure $S_{\mathrm{cell}}^* \in [S_{\mathrm{lo}}^*, S_{\mathrm{hi}}^*]$ ($S_{\mathrm{hi}}^* - S_{\mathrm{lo}}^* \le 10^{-5}$, $S_{\mathrm{hi}}^* < 5.30627602005238312389915$),
  - Global embeddedness `(E1)–(E4)` (positive Jacobian, strict face-to-face separation, strict non-incident patch/periodic-image separation in $\mathbb{T}^3$, degree-$1$ partition),
  - Finite true-solution corner constants $(C_q^{\mathrm{ub}}, C_A^{\mathrm{ub}})$ on $r \le R_0$ (with exact $c_{16i,\nu_2}^* \equiv 0$), and
  - Uniform outside-ball $C^2$ surrogate bridge tolerances $(\varepsilon_G, \varepsilon_J, \varepsilon_A, \varepsilon_\kappa, \varepsilon_{h_0'})$ on $r \ge R_0$ via the 3-line sector-averaging Agmon inequality $\|D^2 w^*\|_{L^\infty(r \ge R_0)} \le C_{\mathrm{Ag}} \sqrt{r_3 R_4}$.

### Part 2 — Certified Fixed-Period Coupled-$H^1$ Stability (`Gate 20B`)
Reuse the audited `Spec S19` intact-torus coupled $P_1^{\mathrm{CR}}$ + C99 `FE_UPWARD` Rump congruence–Gershgorin Sylvester inertia framework (`interval_ldlt.c`), upgraded to curved `A15`:
1. Build a corner-graded, $O_h$-symmetric conforming coupled triangulation of the intact periodic $\mathbb{T}^3$ `A15` foam complex ($54$ faces, $92$ triple curves, $46$ $K_4$ vertices) with exact shared-$\xi$ charts across every triple curve (including the $6$ flat planar mirror hexagons).
2. Assemble in pure outward-rounded `mpmath.iv` + `FE_UPWARD` C99 using the Theorem 20A certified tolerances $(\varepsilon_G, \varepsilon_J, \varepsilon_A, \varepsilon_\kappa, \varepsilon_{h_0'}, C_q^{\mathrm{ub}}, C_A^{\mathrm{ub}})$: per-triangle under-metrics $G_{\mathrm{under}} \preceq G^*$, dual mesh-certified Hardy caps $(R_0, R_2)$ around `24k` and `6d` (and smooth bounded curvature at `16i`), exact signed HMRR Robin matrices on all $4$ edge orbits (`48, 12, 24, 8`) with strictly positive $\alpha_{\mathrm{rem}} > 0$ on every triangle, and exact $7$-row zero-sum volume Jacobian $C_0$ with certified defect $\delta_{\mathrm{vol}}$.
3. Apply the exact pure-$\pm 1$ dyadic ($\mathbb{Z}/16$, zero $\sqrt{3}$) $D_{4h} = \langle m_x, m_y, m_z, \tau_{4_2} \rangle$ congruence across all $8$ orthogonal blocks covering $100\%$ of all $10$ $O_h$ irreps (`C3_mult = [1, 1, 3, 3, 3, 3, 1, 1]`):
   - `(++-; tau=+)` (`C3_mult = 3`, pure $T_{1u}$, `vol_rank = 0`, `trans_rank = 1`): certify **exact `neg = 1, ambig = 0`** at shift $\mu_{\mathrm{cert}} \ge 2.0$,
   - `(++-; tau=-)` (`C3_mult = 3`, pure $T_{2u}$, `vol_rank = 1`), `(+++; tau=+-)` (`C3_mult = 1` each, `vol_rank = 2`), `(--+; tau=+-)` (`C3_mult = 3` each), and `(---; tau=+-)` (`C3_mult = 1` each): certify **exact `neg = 0, ambig = 0`** at $\mu_{\mathrm{cert}} \ge 2.0$ (with volume-defect penalty lift $\gamma(C_0 u)^2 - \gamma \delta_{\mathrm{vol}}^2 \|u\|_{L^2}^2$ on the $3$ volume-active blocks).
   - Total global negative pivot count across $\mathbb{T}^3$ equals **exactly $3$**, proving $\lambda_4(\mathrm{A15}, \mathbb{T}^3) \ge \mu_{\mathrm{cert}} \ge 2.0 > 0$.

---

## 4. Pre-Registered Quantitative Pass / Kill Gates

| Gate | Target Deliverable | Mandatory Pass Criterion (`[P]`) | Hard Kill / Escalation Trigger |
| :--- | :--- | :--- | :--- |
| **`Gate 20A-2A`** | 106-bit `dd_iv_core.h` + 2D Taylor Model outward-rounded interval enclosure of `A15_RECT48_Y3REG` | Certified upper bounds $Y_0^{(3),\mathrm{ub}} \le 2\times 10^{-12}$ (matched $w_{\mathrm{vol}}=20, w_{\mathrm{dir}}=6$), $Y_0^{(4),\mathrm{ub}} \le 5\times 10^{-11}$, certified geometry/curvature/Robin bounds (`|grad h|`, `|D^2 h|`, `|K|`, `|A|^2`, `|q_b|`, `|q_b'|`), certified global embeddedness `(E1)–(E4)` of $\bar{\Sigma}$, certified $S_{\mathrm{cell}}(\bar{\Sigma})$ enclosure width $\le 10^{-12}$ | Any non-finite interval, uncovered domain sliver, or $Y_0^{(3),\mathrm{ub}} > 5\times 10^{-12}$ -> refine Taylor Model subdivision grid (never weaken error bounds) |
| **`Gate 20A-2B`** | Certified $A_{1g}$ `FE_UPWARD` Sylvester inertia + interval-certified pure-analytic $K_3$ & graded Gårding $(K_{4,\mathrm{high}}, K_{4,\mathrm{mid}}, C_{4,3})$ | Certified $\lambda_{1,\mathrm{cert}}(A_{1g}) \ge 25.0$, $\alpha_{1,\mathrm{cert}}(A_{1g}) \ge 0.80$ (`neg = 0, ambig = 0`), certified $\beta_{\mathrm{vol}} > 0$, $\theta_3, \theta_4 < 0.5$, zero black-box ADN constants, `M_ann = 0, c_proj = 1.0`, certified finite $K_3 \le 6\times 10^4$, $K_{4,\mathrm{high}} \le 50$ | Any `ambig > 0` or $\lambda_{1,\mathrm{cert}} < 22.0$ -> refine $A_{1g}$ mesh; if any analytic link fails -> halt and report honest blocker |
| **`Gate 20A-2C`** | Interval-certified explicit nonlinear constants & Two-Norm Contraction Closure (**Theorem 20A**) | Certified explicit $(L_{33}, L_{\mathrm{tame}}, L_{33}^{(4)}, L_{\mathrm{quad4}})$ with matched $(w_{\mathrm{vol}}=20, w_{\mathrm{dir}}=6)$, strict $q_3 < 1$, strict $\eta_{4,\mathrm{high}} < 1$, finite $r_3, R_4$, certified `(E1)–(E4)` for $\Sigma^*$, $S_{\mathrm{hi}}^* - S_{\mathrm{lo}}^* \le 10^{-5}$ with $S_{\mathrm{hi}}^* < 5.30627602005238312389915$, finite $(C_q^{\mathrm{ub}}, C_A^{\mathrm{ub}})$ and outside-ball $C^2$ tolerances $\le 10^{-3}$ | If $q_3 \ge 1$ or $\eta_{4,\mathrm{high}} \ge 1$ -> halt and diagnose (never drop terms or use unproved constants) |
| **`Gate 20B`** | Intact-torus `A15` $P_1^{\mathrm{CR}}$ assembly + 8-block dyadic $D_{4h}$ `FE_UPWARD` Sylvester inertia (**Theorem 20B**) | $\alpha_{\mathrm{rem}} > 0$ on every triangle, exact $D_{4h}$ orthonormality (`< 1e-14`) & equivariance (`< 1e-13`), `neg = 1` on `(++-; tau=+)`, `neg = 0` on all other $7$ blocks, `ambig = 0` everywhere, Gershgorin gap $> 0.99$, certifying $\lambda_4(\mathrm{A15}, \mathbb{T}^3) \ge \mu_{\mathrm{cert}} \ge 2.0 > 0$ | Any `ambig > 0`, negative $\alpha_{\mathrm{rem}}$, or excess negative pivot -> refine mesh/Hardy parameters; never drop constraints |
| **`Audit V10`** | Independent `L3` Audit (persistent unexposed Claude Code Opus `xhigh`, 100% isolated from debates) | Independent end-to-end re-execution + line-by-line mathematical, interval-soundness, and code audit yielding `UNCONDITIONAL PASS [P]` (`0` P0, `0` P1) | Any P0/P1 finding blocks `[P]` promotion until resolved and re-verified |

---

## 5. Mandatory Soundness, Sanitization & Reproducibility Standards (Inherited from Audits V9 / V9b)

1. **Zero Unverified Rounding & Zero `libm` Trust:** All C99 106-bit intervals use `experiments/scripts/dd_iv_core.h` (exact Knuth TwoSum + FMA TwoProd with subnormal guards, compiler barriers, zero `libm` calls, verified `ddiv_self_test()`); all C99 Sylvester inertia uses `FE_UPWARD` + `barrier_d` (`interval_ldlt.c`); all `mpmath.iv -> float64` bounds use runtime-asserted directed `f64_dn`/`f64_up`; all decimal outputs use exact dyadic `_mpi_` `iv_str_dn`/`iv_str_up`.
2. **100% Domain & Boundary Cover:** Every 2D face integral, 1D edge integral, and pointwise supremum bound covers $100\%$ of $\Omega_1, \Omega_2$, all vertex caps $r \le r_{\mathrm{core}}$ (via explicit analytic jet tail bounds), all 3 log-polar rings, the full bulk, and all 4 edge orbits with zero omitted slivers.
3. **Self-Contained Reproducibility & Sanitization:** Every verification script loads only tracked repository artifacts (zero dependency on untracked working directories). Every committed script, JSON certificate, and document must pass strict sanitization (zero absolute home paths, internal orchestration/dispatch/task IDs, or untracked scratch paths).
