> **E1 READING COPY — not the pre-registered source file.** This file is distributed in the verification archive at the path of the pre-registered specification `docs/specs/S20v3_certified_curved_a15_hanzawa_quotient_theorem.md`, whose original bytes have SHA-256 `061d6180e138ce5faddae8dfa87a2ccb30b22ed8e682dc47a7efb1df4b7f97fa` and are preserved unmodified in the project repository. Following erratum E1 and the "E1 implementation decision" of `docs/specs/S20v2_A1_amendment_log.md`, the interval-precision label was corrected at 1 place(s) in the body below: only the three digits immediately before the "-bit" suffix were replaced (new value 169, the significand precision `mp.iv.prec` given by `mp.iv.dps = 50`; the superseded value is the one quoted in erratum E1 of that log). Every other byte of the body, including every historical SHA-256 pin, is unchanged, so line numbers of the original are shifted by four here. Deleting this header (four lines, through the blank line after the end marker) and restoring the superseded digits at those 1 place(s) reproduces the original file bit for bit; `paper3/scripts/build_release_packages.py --check-e1` verifies this.

<!-- END OF E1 READING-COPY HEADER -->

# Spec S20v3 — Unconditional `[P]` Computer-Assisted Proof of Curved Weaire–Phelan (`A15`) Equilibrium, Regularity, Embeddedness, Area Enclosure & Fixed-Period Coupled-$H^1$ Stability via Smooth-Frame Hanzawa Immersion, Hilbert Quotient-Trace Codomain & Diagonal-Weighted Two-Norm Contraction

- **Status:** SEALED PRE-REGISTRATION (Successor to sealed `docs/specs/S20_certified_curved_a15_theorem.md` and `docs/specs/S20v2_certified_curved_a15_twonorm_graded_theorem.md`, both of which remain untouched; committed on `research/cycle6` prior to implementing or executing any S20v3 code changes)
- **Branch:** `research/cycle6` (following Audit V10 Round 2 at `241d9d6` / audited commit `b321e71` and Round D20 blind cross-family abduction + zero-budget verification `docs/debates/D20_decision_summary.md`)
- **Pinned Deterministic Surrogate Artifact:** `structures/certificates/s20v2_a15_rect48_y3reg_surrogate.json` (`surrogate_id = A15_RECT48_Y3REG`, 4-limb IEEE-754 hex quad-double coefficients, file SHA-256 `939d10af763d04fef49ff9c1b53ee2f033e8602c091069dff6e02dd1dc6375b4`) and `structures/certificates/s20v2_a15_rect48_y3reg_ltps.json` (`125e3d00f9d538130d64cc82c8c6e0a91c853b086877540d34088dddf31aa2ee`).
- **Complete Audit V10 Round 2 Closure Map:** Directly and structurally closes **100%** of Audit V10 Round 2 findings: **`P0-A`** (Dirichlet lift $H^3$ vs $H^{5/2}$), **`P0-B`** (`inc48` composition derivative loss & $R_0^{-1/2}$ weight), **`P1-A`** (unweighted $\rho$-boundary `L33`/`L_tame`), **`P2-A`..`P2-F`** (singular corner curvature, planar strip length, Gate 20B cap exponent & `6d` `C_dq`, inner $r_{\mathrm{loc}}/r_{uv}$ factor, residual literals & strip tolerances, spec/code drift), plus **`N6`–`N8`** (docstring, explicit $D^3 N$ boundary couplings, and explicit $H^{1/2}$–$H^{-1/2}$ Neumann duality in `C_bulk_3` / `C_bulk_4`).
- **Evidence Target:** Unconditional `[P]` — independently verified by the persistent unexposed `L3` Verifier (`Audit V10 Round 3`) with `0` P0 and `0` P1 findings.

---

## 1. Target Theorems (`[P]`)

The exact target theorems (**Theorem 20A `[P]`** — curved equal-volume `A15` existence, local uniqueness, log-free $K_4$ corner regularity, global embeddedness `(E1)–(E4)`, and certified normalized area $S_{\mathrm{cell}}^* \in [S_{\mathrm{lo}}^*, S_{\mathrm{hi}}^*]$ with $S_{\mathrm{hi}}^* - S_{\mathrm{lo}}^* \le 10^{-5}$ and $S_{\mathrm{hi}}^* < 5.30627602005238312389915$; and **Theorem 20B `[P]`** — fixed-period continuous coupled-$H^1$ volume-constrained stability $\lambda_4(\mathrm{A15}, \mathbb{T}^3) \ge \mu_{\mathrm{cert}} \ge 2.0 > 0$ on the intact 54-face $\mathbb{T}^3$) are **preserved verbatim** from Section 1 of Spec S20v2.

---

## 2. Exact Functional Spaces, Smooth-Frame Hanzawa Immersion & Matched Norms

### 2.1 Reference Complex $\bar{\Sigma}$ and $C^{5,1}$ Smooth Reference Frame $\tilde{h}_\alpha^{\mathrm{sm}}$
Let $\bar{\Sigma}$ be the pinned `A15_RECT48_Y3REG` surrogate ($h_1$ on $\Omega_1 = F_1^+$, $h_2$ on $\Omega_2 = F_2^+$, flat mirror hexagon $F_3$), which uses $C^{4,1}$ clamped `smoothstep5` $S_5(t) = t^5(126 - 420t + 540t^2 - 315t^3 + 70t^4)$ across the 3 log-polar rings on $[r_{\mathrm{core}}, r_{\mathrm{out}}] = [2\times 10^{-4}, 0.065]$.
Define the fixed $C^{5,1}$ smooth reference surface $\tilde{h}_\alpha^{\mathrm{sm}}$ on $\Omega_\alpha$ ($\alpha \in \{1, 2\}$) by the **exact same** corner LTPS + 3-ring + bulk polynomial formula with `smoothstep5` replaced by the $C^{5,1}$ degree-11 polynomial `smoothstep6`:
$$S_6(t) := t^6(462 - 1980 t + 3465 t^2 - 3080 t^3 + 1386 t^4 - 252 t^5), \qquad S_6(0)=0,\; S_6(1)=1,\; S_6^{(1..5)}(0)=S_6^{(1..5)}(1)=0.$$
Then:
- $\delta h_\alpha := h_\alpha - \tilde{h}_\alpha^{\mathrm{sm}} \equiv 0$ identically on $r \le 2\times 10^{-4}$ and on $r \ge 0.065$,
- $\tilde{h}_\alpha^{\mathrm{sm}} \in C^{5,1}_{\mathrm{loc}}(\overline{\Omega}_\alpha \setminus \{\text{corners}\})$ has continuous $D^5 \tilde{h}_\alpha^{\mathrm{sm}}$, and
- $\|\delta h_\alpha\|_{C^k_{\mathrm{wt}}}$ ($k = 1, 2, 3, 4$) is interval-certified in 106-bit C99 over the ring annulus $[2\times 10^{-4}, 0.065]$ (and is zero outside).

### 2.2 Exact Nonlinear Slaved Corner Jet & Smooth-Frame Boundary-Aligned Hanzawa Immersion (Closes `P0-B` & Astra Attacks 1–2)
Fix the reference domains $\Omega_1, \Omega_2$ and continuum unknowns $z = (W, s) = (W_1, W_2, s_{\mathrm{pos}}, s_{\mathrm{dp}}, s_{\mathrm{rot}}, s_{\nu_2}, s_{\nu_3}) \in V_\gamma^m(\Omega_1) \times V_\gamma^m(\Omega_2) \times \mathbb{R}^{10}$, partitioned into the 5 physical scalar groups:
- $s_{\mathrm{pos}} = (\delta a_k, \delta b_k, \delta s_i) \in \mathbb{R}^3$ (driving the fixed-domain polynomial pullback diffeomorphism $\Psi_{\alpha, s_{\mathrm{pos}}} : \Omega_\alpha \to \Omega_\alpha(s_{\mathrm{pos}})$),
- $s_{\mathrm{dp}} = \delta(\Delta p) \in \mathbb{R}$ (CMC pressure jump),
- $s_{\mathrm{rot}} = (\delta \omega_{24k}, \delta \omega_{16i}) \in \mathbb{R}^2$ (local $K_4$ tangent-cone rigid rotations),
- $s_{\nu_2} = (\delta c_{24k,\nu_2}, \delta c_{6d,\nu_2}) \in \mathbb{R}^2$ and $s_{\nu_3} = (\delta c_{24k,\nu_3}, \delta c_{16i,\nu_3}) \in \mathbb{R}^2$ (homogeneous $K_4$ singular jet amplitudes).

1. **Exact Nonlinear Slaved $K_4$ Corner Jet (Closes Astra Attack 1):**
   At each $K_4$ corner orbit $v \in \{24k, 16i, 6d\}$ (with exact $C_3$ extinction $c_{16i,\nu_2} \equiv 0$ and $D_{2d}$ extinction $c_{6d,\nu_3} \equiv 0$), the local tangent-cone graph height is parameterized by the exact log-free polynomial jet:
   $$J_v(r,\theta; s) = c_{v,\nu_2} r^{\nu_2} \phi_{v,\nu_2}(\theta) + \Delta p\, r^2 \phi_{v,2}(\theta) + \Big(c_{v,\nu_3} \phi_{v,\nu_3}^{\mathrm{hom}}(\theta) + c_{v,\nu_2}^2 \phi_{v,\nu_3}^{\mathrm{quad}}(\theta)\Big) r^{\nu_3} + \Delta p\, c_{v,\nu_2} r^{\nu_2+1} \phi_{v,\nu_2+1}^{\mathrm{part}}(\theta) + J_v^{\mathrm{frozen}}(r,\theta),$$
   where $\phi_{v,\nu_3}^{\mathrm{quad}} \perp_{L^2(\Gamma_{K_4})} \ker M(\nu_3)$ and $\phi_{v,\nu_2+1}^{\mathrm{part}}$ are certified in 169-bit `mp.iv` to cancel ALL $O(r^{2\nu_2 - 2})$ quadratic angle forcing and ALL $O(r^{\nu_2})$ $\Delta p \cdot c_{\nu_2}$ cross forcing **identically** for every $s \in \mathbb{R}^{10}$ (zero $\ln r$ terms, because $\ker M(\nu_2)$ forces $V_{\mathrm{quad}} \perp \ker M(\nu_3)^T$ identically). Every surviving nonlinear corner term has angle/PDE residual order $\ge 3\nu_2 - 3$ (or $r^2$ for $\Delta p^2$), whose $\rho^{-4.5}$-weighted integral $\int_0^{R_0} r^{6\nu_2 - 10.5}\,dr = \int_0^{R_0} r^{-0.6344}\,dr < \infty$ is explicitly interval-certified in both $Y_3$ and $Y_4$.

2. **Exact Smooth-Frame Boundary-Aligned Hanzawa Collar Immersion (Closes `P0-B` & Astra Attack 2):**
   Define the $C^\infty$ conical collar thickness on each $e_{48}$ edge:
   $$h_{\mathrm{sm}}(r) := \frac{h_0\, c_{\mathrm{ang}}\, r}{\big(h_0^4 + (c_{\mathrm{ang}}\, r)^4\big)^{1/4}}, \qquad h_0 = 0.135,\quad c_{\mathrm{ang}} = 0.95$$
   (strictly $C^\infty$ for $r > 0$, strictly $< \min(h_0, c_{\mathrm{ang}} r)$, zero kink at $h_0/c_{\mathrm{ang}}$), giving pairwise-disjoint conical collars $\Omega_{\mathrm{col}}(e_{48b}), \Omega_{\mathrm{col}}(e_{48a}) \subset F_1^+$ and $\Omega_{\mathrm{col}}(e_{48,2}) \subset F_2^+$ (and $\Omega_{\mathrm{col}}(e_8) \subset F_2^+$ disjoint from $\Omega_{\mathrm{col}}(e_{48,2})$).
   Along the reference triple curve $\Gamma_{48}^0(\xi)$ ($\xi \in [0, L_{48}]$), let $\mathbf{q}_{1b}(\xi), \mathbf{q}_{1a}(\xi) \in (\tilde T_{48}^{\mathrm{sm}}(\xi))^\perp$ be the unique smooth transverse basis satisfying $\mathbf{q}_{1b}\cdot \tilde N_{1b}^{\mathrm{sm}} = 1/\sqrt{1+|\nabla\tilde h_{1b}^{\mathrm{sm}}|^2}$, $\mathbf{q}_{1b}\cdot \tilde{\tilde N}_{1a}^{\mathrm{sm}} = 0$, $\mathbf{q}_{1a}\cdot \tilde N_{1b}^{\mathrm{sm}} = 0$, $\mathbf{q}_{1a}\cdot \tilde{\tilde N}_{1a}^{\mathrm{sm}} = 1/\sqrt{1+|\nabla\tilde h_{1a}^{\mathrm{sm}}|^2}$.
   Define the 2D-to-2D strip pullback $\Theta_{\beta\leftarrow\alpha}(\gamma_\alpha(\xi) + d\,\mathbf{d}_\alpha) := \gamma_\beta(\xi) + d\,\mathbf{d}_\beta$ ($\alpha, \beta \in \{1b, 1a, 2\}$) and the optimal one-sided $C^{3,1}$ polynomial cutoff:
   $$\eta_{\mathrm{Hanz}}(t) := (1 - t)^4 \big(1 + \tfrac{21}{10} t + \tfrac{5}{2} t^2\big), \qquad \eta_{\mathrm{Hanz}}(0) = 1,\; \eta_{\mathrm{Hanz}}^{(0..3)}(1) = 0.$$
   For $W_1 \in V_\gamma^m(\Omega_1)$, define the **linear, bounded** 2D horizontal collar shifts $\psi_\alpha(x; W_1) \in V_\gamma^m(\Omega_\alpha; \mathbb{R}^2)$ supported on $\overline{\Omega_{\mathrm{col}}(e_{48,\alpha})}$ by:
   $$\psi_\alpha(\gamma_\alpha(\xi) + d\,\mathbf{d}_\alpha;\, W_1) := \eta_{\mathrm{Hanz}}\!\left(\frac{d}{h_{\mathrm{sm}}(\xi)}\right) \Big[ \mathbf{a}_{\alpha,b}(\xi)\, (W_1 \circ \Theta_{1b\leftarrow\alpha}) + \mathbf{a}_{\alpha,a}(\xi)\, (W_1 \circ \Theta_{1a\leftarrow\alpha}) \Big],$$
   where $\mathbf{a}_{\alpha,\beta}(\xi) = (\mathbf{q}_\beta(\xi)\cdot E_{\alpha,u},\; \mathbf{q}_\beta(\xi)\cdot E_{\alpha,v})$ (with $C_3^{-1}$ applied for $\alpha = 1a$).
   Define the perturbed 3D sheet immersion over the fixed reference domain $\Omega_\alpha$ ($\alpha \in \{1, 2\}$) by:
   $$X_\alpha(x; W, s) := \Big(\Phi_\alpha(x; W_1, s),\;\; h_\alpha^{\mathrm{pull}}(x; s) + \psi_\alpha(x; W_1)\cdot \nabla \tilde h_\alpha^{\mathrm{sm}}(x) + W_\alpha(x)\Big), \qquad \Phi_\alpha := \Psi_{\alpha, s_{\mathrm{pos}}} + \psi_\alpha.$$
   **Exact Structural Consequences:**
   - **Exact Surrogate Anchor:** At $(W, s) = (0, 0)$, $X_\alpha(x; 0, 0) \equiv \bar X_\alpha(x)$ bit-identically.
   - **Exact Affine-Linear Incidence (`L_{33,\mathrm{inc48}} \equiv 0`, `L_{\mathrm{tame},\mathrm{inc48}} \equiv 0`):** Along $e_{48}$, $X_{1b}(\gamma_{1b}(\xi)) \equiv C_3 X_{1a}(\gamma_{1a}(\xi))$ identically for all $W_1$, and
     $$F_{\mathrm{inc48}}(W_1, W_2, s) = g_{\mathrm{inc},0}(\xi; s) + W_2(\gamma_2(\xi)) - c_{2b}(\xi) W_{1b}(\gamma_{1b}(\xi)) - c_{2a}(\xi) W_{1a}(\gamma_{1a}(\xi))$$
     is **100% affine-linear** in $(W_1, W_2)$ — eliminating composition derivative loss and $R_0^{-1/2}$ nonlinear amplification identically.
   - **Exact Pointwise Graph-Pullback Identity (Zero Pure-$\psi$ Bloat, Zero $D^5 h_0$):** For every $x \in \Omega_\alpha$,
     $$X_\alpha(x; W, 0) \;\equiv\; \Big(\Phi_\alpha(x),\;\; \tilde h_\alpha^{\mathrm{sm}}(\Phi_\alpha(x)) + \delta h_\alpha(x) + W_\alpha(x) - R_{2,\tilde h_\alpha^{\mathrm{sm}}}(x; \psi_\alpha(x))\Big),$$
     where $R_{2,\tilde h^{\mathrm{sm}}}(x; \psi) = \int_0^1 (1-t) D^2 \tilde h^{\mathrm{sm}}(x + t\psi)[\psi, \psi]\,dt$ differentiates only the $C^{5,1}$ smooth frame $\tilde h_\alpha^{\mathrm{sm}}$, while $\delta h_\alpha(x)$ is evaluated at fixed $x$ (using at most $D^3 h_0$ in $Y_3$ and $D^4 h_0$ in $Y_4$ — **zero $D^5 h_0$ anywhere**!).
   - **Exact Linearized Operator Conjugacy:** At $(0, 0)$, $D\mathcal{F}(0) = L_0 \circ (I + E_{\mathrm{frame}}) + \delta R_{\mathrm{res}}$, where $E_{\mathrm{frame}}(W) = (\nabla \tilde h^{\mathrm{sm}} - \nabla h_0) \cdot \psi(W_1)$ satisfies $\|E_{\mathrm{frame}}\|_{V_\gamma^3 \to V_\gamma^3} < 0.05$ and $\|L_0^{-1} \delta R_{\mathrm{res}}\| < 10^{-4}$ (certified in Gate 20A-2B!), and in Stage 2 ($Y_4$) the top-symbol defect $K_{4,\mathrm{high}} \varepsilon_{\mathrm{fr}} C_{\psi,4,\mathrm{top}} < 0.05$ is absorbed directly on the RHS with zero $V_\gamma^4$ Neumann inversion of $E_{\mathrm{frame}}$.

### 2.3 Diagonal-Weighted Domain Hilbert Spaces $X_{m,W}$ and Exact Matched Target Hilbert Spaces $Y_m$
Fix $R_0 = 0.14$, $\gamma = 2.75$, $\rho(x) = \min(1, r_{\mathrm{corner}}(x)/R_0)$, and the pre-registered rational equilibration weights:
- **Domain Diagonal Scalar Weights (`X_{m,W}`, Closes Astra Attacks 3–4):**
  $$\omega_{\mathrm{pos}} = 200,\quad \omega_{\mathrm{dp}} = 100,\quad \omega_{\mathrm{rot}} = 40,\quad \omega_{\nu_2} = 12,\quad \omega_{\nu_3} = 6,$$
  $$\|(W, s)\|_{X_{m,W}}^2 := \sum_{\alpha=1}^2 \sum_{k=0}^m \int_{\Omega_\alpha} \rho^{2(k - 1 - \gamma)} R_0^{2(k - 1)} |D^k W_\alpha|^2\,dA + \sum_{g \in \{\mathrm{pos},\mathrm{dp},\mathrm{rot},\nu_2,\nu_3\}} \omega_g^2 \|s_g\|_2^2.$$
  Because $X_{4,W}$ is a single reflexive Hilbert space continuously embedded in $X_{3,W}$, every closed ball $B_{X_{4,W}}(0, R_4)$ is weakly compact in $X_{4,W}$ and therefore closed in $X_{3,W}$.
- **Target Equilibration Weights:** $w_{\mathrm{vol}} = 20.0$, $w_{\mathrm{dir}} = 3.0$ (on $k_b = 0$ channels `e8`, `inc48`), unit weight $1.0$ on all interior PDE channels and $k_b = 1$ angle channels (`e12`, `e24`, `ang48`).
- **Exact $k_b = 0$ Hilbert Collar Quotient-Trace Norm (`Y_{m,\mathrm{dir}}`, Closes `P0-A`):**
  For $b \in \{e_8, \mathrm{inc}_{48}\}$ on disjoint faces ($F_2^+$ for $e_8$, $F_1^+$ for $\mathrm{inc}_{48}$), let
  $$V_{\gamma,\mathrm{col}}^m(e_b) := \big\{ v \in V_\gamma^m(\Omega_{f(b)}) : \mathrm{supp}(v) \subset \overline{\Omega_{\mathrm{col}}(e_b)},\; \mathrm{tr}_{e_b}(\partial_n v) = 0 \big\},$$
  $$\|g\|_{Y_{m,\mathrm{dir}}(e_b)} := w_{\mathrm{dir}} \inf\big\{ \|v\|_{V_\gamma^m(\Omega_{f(b)})} : v \in V_{\gamma,\mathrm{col}}^m(e_b),\; \mathrm{tr}_{e_b}(v) = g \big\}.$$
  Then the orthogonal minimal-energy lift $E_{\mathrm{quot},m}$ has **exact** operator norm $1/w_{\mathrm{dir}} = 1/3$ ($m = 3, 4$, zero $k^{1/2}$ loss!), $Y_{4,\mathrm{dir}} \hookrightarrow Y_{3,\mathrm{dir}}$ with norm $\le 1$, and smooth surrogate residuals $g_0$ are soundly upper-bounded via $\inf \le w_{\mathrm{dir}} \|\eta_{2m-1}(d/h_{\mathrm{sm}}) g_0\|_{V_\gamma^m}$ ($\eta_5$ quintic Hermite for $m=3$, $\eta_7$ septic Hermite for $m=4$) using certified 106-bit C99 1D edge integrals $e_0 \dots e_m$ with full singular corner curvature Jacobian!
- **Exact $k_b = 1$ Weighted Kondratiev Slobodeckij Norm (`Y_{m,\mathrm{ang}}`, Closes `P1-A`):**
  With $e_j(g) := \int_e \rho^{2(j+1-\gamma)-1} R_0^{2j+1} |\partial_s^j g|^2\,ds$ ($k_b = 1$):
  $$\|g\|_{Y_3(e)}^2 := e_0(g) + e_1(g) + R_0^4 \big|\rho^{-0.75} g'\big|_{H^{1/2}_{\mathrm{Slob}}(e)}^2,$$
  $$\|g\|_{Y_4(e)}^2 := e_0(g) + e_1(g) + e_2(g) + R_0^6 \big|\rho^{+0.25} g''\big|_{H^{1/2}_{\mathrm{Slob}}(e)}^2,$$
  where $|v|_{H^{1/2}_{\mathrm{Slob}}(e)}^2 := \frac{1}{2\pi} \iint_{e\times e} \frac{|v(s)-v(t)|^2}{|s-t|^2}\,ds\,dt$.
  By the **5-line elementary Fubini–Cauchy–Schwarz lemma** (splitting $|s-t| \le \varepsilon R_0 \min(\rho(s), \rho(t))$ vs $> \varepsilon R_0 \min(\rho(s), \rho(t))$ for any $\varepsilon \in (0, 1/2]$), both weighted Slobodeckij seminorms are rigorously upper-bounded directly by Gate 20A-2A's certified integer integrals $(e_0, e_1, e_2, e_3)$, while matching the exact weighted strip traces from $X_{3,W}$ ($v = \rho^{-0.75} D^2 W$) and $X_{4,W}$ ($v = \rho^{+0.25} D^3 W$) with zero weight mismatch!

---

## 3. Exact Remediation of All Remaining Audit V10 Round 2 Findings (`P2-A`..`P2-F`, `N6`–`N8`)

1. **`P2-A` (Singular Corner Curvature):** All strip $H^{1/2}$ commutators use the exact 1-line $C^{0,0.64}$ Hölder integral $\frac{1}{2\pi}(C_{kg,\mathrm{sing}}/0.64)^2 \frac{2 L^{0.28}}{0.28}$ plus bulk $\kappa_g$; the Fermi collar in `C_bulk_3`/`C_bulk_4` is explicitly restricted to the bulk support $r \ge f_b R_0$ (with certified $\kappa_g$ on $r \ge f_b R_0$); and the quotient witness $v_{\mathrm{wit},m}$ uses the all-$r$ singular curvature Jacobian $1 \pm d (C_{kg,\mathrm{sing}} r^{-0.36} + \kappa_{g,\mathrm{bulk}})$ (strictly bounded below because $d \le c_{\mathrm{ang}} r \implies d\, r^{-0.36} \le c_{\mathrm{ang}} r^{0.64}$!).
2. **`P2-B` (Planar Edge Length in Strip $L^4$ & Stale Comment):** Replace 3D `L_lo` in `4 / L_lo` by certified planar lower bound $L_{\mathrm{plan},\mathrm{lo}} := L_{3\mathrm{D},\mathrm{lo}} / \sqrt{g_{\max}}$; update stale comment at `2C:486`.
3. **`P2-C` (Gate 20B Cap Sign Proof & `6d` `C_dq`):** Export exact `C_dq_6d_r_le_0p065_ub` for `e24@6d` in the edge certificate; prove the cap sign on $(0, 10^{-4}]$ using the exact leading perturbation $|\delta c_{\nu_2}|$ on the **exact** exponent $\nu_2 - 2$ separately from the $r^{\nu_3 - 2}$ and constant remainders (zero $-0.36$ vs $-0.3557$ mismatch!).
4. **`P2-D` (Inner Local-Radius Ratio):** Multiply inner `eval_orb_geom_box` ($r_{\mathrm{loc}} \le 0.060$) $D^2$ by $(r_{\mathrm{loc}}/r_{uv})_{\max}^{0.36}$ and $|A|^2$ by $(r_{\mathrm{loc}}/r_{uv})_{\max}^{0.72}$.
5. **`P2-E` (Residual Literals & Strip Tolerances):** Runtime-assert `max_grad_all_ub(F1/F2) + dgrad_tot_ub <= p_f1 / p_f2` in `2C`; replace literal `1.375` with derived `0.5 * GAMMA_IV`; eliminate `-1e-6`/`-1e-3` half-face strip tolerances cleanly (exact `>= 0` on symmetric half-face or full-face `mult = 2` where the curved edge crosses a coordinate box boundary).
6. **`P2-F` (Spec/Code Alignment):** All active constants (`h0 = 0.135`, `c_ang = 0.95`, `C_lap,3 <= 4.2467`, `w_dir = 3.0`, $\omega_g = (200, 100, 40, 12, 6)$, `eta_Hanz`, `S_6`) are pinned identically in this spec and enforced by runtime assertions in code.
7. **`N6`, `N7`, `N8`:** Update stale docstring at `2C:19`; include explicit $D^3 N[\partial_s \nabla h_0, \nabla w, \nabla w]$ couplings in all weighted angle bounds ($Y_3$ and $Y_4$); include explicit $H^{1/2}$–$H^{-1/2}$ Neumann duality factor $\sqrt{C_{\mathrm{Ric}}^2 / \delta}$ ($\delta = 0.20$) on $g_N$ in `C_bulk_3` (`M3_dim`) and `C_bulk_4` (`K4_high`); and include an explicit lift-to-$Y_m$ transfer factor $\Lambda_{\mathrm{lift},m}$ in both $K_3$ and $K_{4,\mathrm{high}}$!

---

## 4. Pre-Registered Quantitative Pass / Kill Gates (Spec S20v3)

| Gate | Target Deliverable | Mandatory Pass Criterion (`[P]`) | Hard Kill / Escalation Trigger |
| :--- | :--- | :--- | :--- |
| **`Gate 20A-2A`** | Pinned 2D bulk certificate (`1d4444f4...`) + S20v3 106-bit C99 Edge/Smooth-Frame Supplement (`S20v3_gate20a2a_supplement_certificate.json`) | Exact knot-bracketed `e_0..e_4` for `e8`/`inc48`, `a_0..a_3` for `e12`/`e24`/`ang48`, exact `C_dq_6d_r_le_0p065_ub`, exact $C^{5,1}$ `S_6` smooth-frame bounds (`delta_h`, `D^k h_sm`), yielding $Y_0^{(3),\mathrm{ub}} \le 3\times 10^{-12}$ (quotient-trace + Fubini-weighted norms) and $Y_0^{(4),\mathrm{ub}} \le 10^{-10}$, preserving $S_{\mathrm{cell}}(\bar\Sigma)$ and `(E1)–(E4)` | Any uncovered segment, `nfail > 0`, or $Y_0^{(3),\mathrm{ub}} > 5\times 10^{-12}$ -> refine knot brackets; never weaken bounds |
| **`Gate 20A-2B`** | S20v3 Certified $A_{1g}$ `FE_UPWARD` Sylvester Inertia + Pure-Analytic Quotient-Lift $K_{3,W}$ & Graded Gårding $(K_{4,\mathrm{high}}, K_{4,\mathrm{mid}}, C_{4,3})$ | $\lambda_{1,\mathrm{cert}} \ge 25.0$, $\alpha_{1,\mathrm{cert}} \ge 0.80$ (`neg = 0, ambig = 0`), $\beta_{\mathrm{vol}} > 0$, $\theta_3, \theta_4 < 0.5$, $\|E_{\mathrm{frame}}\|_{V_\gamma^3} < 0.05$, $K_{4,\mathrm{high}}\varepsilon_{\mathrm{fr}} C_{\psi,4,\mathrm{top}} < 0.05$, explicit $\Lambda_{\mathrm{lift},m}$ & Neumann $H^{3/2}$ duality in `C_bulk_3`/`C_bulk_4`, certified $K_{3,W} \le 2.0\times 10^4$, $K_{4,\mathrm{high}} \le 50$ | Any `ambig > 0`, $\|E_{\mathrm{frame}}\| \ge 0.1$, or `K3_W > 2.5e4` -> halt and diagnose |
| **`Gate 20A-2C`** | S20v3 Explicit Full-$\rho$-Weighted + Graph-Identity Hanzawa Nonlinear Constants & Two-Norm Contraction Closure (**Theorem 20A `[P]`**) | Exact $L_{33,\mathrm{inc48}} \equiv 0$, $L_{\mathrm{tame},\mathrm{inc48}} \equiv 0$, full $\rho$-weighted `L33_ang` + `P2-A/B` + `N7`, exact slaved-jet corner bounds, exact Hanzawa graph-identity `L33_int`, strict $q_{3,W} < 1$, strict $\eta_{4,\mathrm{high}} < 1$, `(E1)–(E4)` PASS, $S_{\mathrm{hi}}^* - S_{\mathrm{lo}}^* \le 10^{-5}$ with $S_{\mathrm{hi}}^* < 5.30627602005238312389915$, bridge tolerances $\le 10^{-3}$ | $q_{3,W} \ge 1$ or $\eta_{4,\mathrm{high}} \ge 1$ -> halt and diagnose (zero dropped terms) |
| **`Gate 20B`** | S20v3 Intact-Torus Coupled $P_1^{\mathrm{CR}}$ + 8-Block Dyadic $D_{4h}$ `FE_UPWARD` Sylvester Inertia (**Theorem 20B `[P]`**) | Exact $\nu_2 - 2$ cap sign proof with `C_dq_6d` & explicit $|\delta c_{\nu_2}|$, $\alpha_{\mathrm{rem}} > 0$ on every triangle, `neg = 1` on `(++-; tau=+)`, `neg = 0` on all 7 other blocks, `ambig = 0` everywhere, $\lambda_4(\mathrm{A15}, \mathbb{T}^3) \ge \mu_{\mathrm{cert}} \ge 2.0 > 0$ | Any `ambig > 0` or cap sign failure -> halt |
| **`Audit V10 Round 3`** | Independent `L3` Audit (persistent unexposed Claude Code Opus `xhigh`, 100% isolated from debates and untracked working directories) | Independent end-to-end re-execution + line-by-line audit yielding **`UNCONDITIONAL PASS [P]`** (`0` P0, `0` P1) | Any P0/P1 finding blocks `[P]` promotion |

---

## 5. Mandatory Soundness, Sanitization & Reproducibility Standards

All soundness, directed-rounding (`dd_iv_core.h`, `FE_UPWARD`, `f64_dn`/`f64_up`, `iv_str_dn`/`iv_str_up`), 100% domain/boundary coverage, SHA-256 chain verification, and `SANITIZE_CLEAN` requirements from Spec S20v2 Section 5 remain strictly in force.
