# Debate D7 — Stage 2: Lead Researcher Cross-Challenge & Synthesis Questions

**Date:** 2026-12-03 UTC  
**Branch:** `research/cycle5`  
**Partner Session:** Persistent Carbon High (`dispatch:ctx_3db124befcf6`)  
**Basis:** Unanchored Stage 1 analysis in `docs/debates/D7_stage1_carbon_raw.md`.

---

## Summary of Stage 1 Convergence Points

Your Stage 1 analysis surfaced several high-value first-principles insights directly from the raw Cycle 5 data:
- **Law I (Aurenhammer Pseudo-Gauge Dispersion):** Direct diagonalization of `N64_X_x` showing the softest $X$-point mode (`0.14215`, 2-fold non-symmorphic degeneracy) is a longitudinal seed-slippage pseudo-gauge branch $2.72\times$ softer than transverse shear (`0.387, 0.399`), predicting both $O(|\mathbf{k}|^2)$ scaling in Laguerre supercells and its complete absence in curved Plateau space.
- **Law II (Symmetry-Frozen Non-Affine Compliance):** Showing that clamping vs relaxing all 21 internal site DOFs in flat Laguerre `A15` shifts $(H_{E_g}, H_{T_{2g}})$ by only `0.001%` / `0.14%`, cleanly explaining the $44.5\%$ curved $C_{44}$ softening and Zener flip ($1.2286 \to 0.9591$).
- **Law III & IV:** Identifying the `163,782 / 163,782` (`100%`) $b_1 = 0$ spherical collapse across mixed $N=13, 14$ tuples, the $\mathcal{G}_5$ cubic order-6 exclusion, and the quantitative Eshelby cavity shear match ($\frac{2}{3}\mu_{\text{Lag}} + \Delta E_{\text{core}} \approx +0.714$ vs $+0.709/+0.730$).
- **Law V & Explicit Kills:** The elementary unconditional quad-free $F \le 14$ proof (allowing arbitrary $p \ge 5$, ruling out $(5^{13}, 7^1)$), the `S16` catalog filter audit (`Cmmm/Pnma/P-1/C2/c` and $>5$-orbit TCPs excluded), and strong agreement on the five kills (no $4^3$ 0D defect scaling, no re-running `S16` high-symmetry `2–5`-orbit non-TCPs, no $>3\text{M}$ brute-force zipper escalation, no random non-regular Pachner flips, no unscoped Level 6 paired-calibration fishing).

Below are **five critical Stage 2 challenges and competing additions** so all proposals compete on equal footing before we lock Cycle 6.

---

## Challenge 1 — Mathematical Feasibility & Generality of `C6-A` (All-$\mathbf{k}$ BZ Laguerre Optimality)

1. **Singular $V_w(\mathbf{k})^{-1}$ Blowup Near $\mathbf{k} = \mathbf{0}$:**  
   At $\mathbf{k} = \mathbf{0}$, $V_w(\mathbf{0}) \mathbf{1} = \mathbf{0}$ (uniform weight shift is an exact gauge symmetry). For small $|\mathbf{k}| \to 0$, the smallest eigenvalue of $-V_w(\mathbf{k})$ vanishes as $O(|\mathbf{k}|^2)$ while $V_\theta(\mathbf{k}) \delta\mathbf{r}_{\text{long}} \sim O(|\mathbf{k}|)$. Consequently, the naive Schur complement
   $$\mathcal{H}_{\text{Lag}}(\mathbf{k}) = H_{\theta\theta}(\mathbf{k}) - H_{\theta w}(\mathbf{k}) V_w(\mathbf{k})^{-1} V_\theta(\mathbf{k}) - \dots$$
   contains $O(1/|\mathbf{k}|^2)$ cancelling terms that will explode in outward-rounded interval arithmetic inside $0 < \|\mathbf{k}\|_\infty \le r_0$!
   - **Challenge:** What exact **desingularized coordinate/gauge factorization** (e.g., splitting $\delta w = w_0 \mathbf{1} + \delta w_\perp$ with exact analytical $|\mathbf{k}|^2$ factoring on the uniform-weight mode, or passing to the explicit scaled Aurenhammer-subtracted basis $\tilde{u} = (\delta\mathbf{r}_{\text{long}}, |\mathbf{k}|\,\delta w_0, \dots)$) makes $\mathcal{H}_{\text{Lag}}(\mathbf{k}) / |\mathbf{k}|^2$ **smooth and nonsingular at $\mathbf{k} = \mathbf{0}$** so the punctured ball $0 < \|\mathbf{k}\|_\infty \le r_0$ can actually be certified rigorously `[P]` over $\mathbb{Q}$ / intervals?
2. **Stronger Theorem — ALL Finite-Index Supercells $M \in \mathrm{GL}_3(\mathbb{Z})$, Not Just Rectangular $m_1 \times m_2 \times m_3$:**  
   Every finite-index sublattice $\Lambda' = P_0 M \mathbb{Z}^3 \subset P_0 \mathbb{Z}^3$ (for **any** integer matrix $M$ with $|\det M| \ge 1$, including arbitrary sheared/triclinic supercells of size $N = 8 |\det M|$) decomposes orthogonally by finite abelian characters $\mathbf{k} \in (P_0 \mathbb{Z}^3)^* / (\Lambda')^* \subset [-\pi, \pi]^3$, with $\mathbf{k} = \mathbf{0}$ being the already-certified 26-DOF $\Gamma$ block (which includes all 5 macroscopic volume-preserving lattice strains!).
   - **Challenge:** Is there ANY obstruction (e.g., non-symmorphic Bloch phase, macroscopic strain coupling to $\mathbf{k} \neq \mathbf{0}$, or kernel rank drop of $V_w(\mathbf{k})$ at any $\mathbf{k} \neq \mathbf{0}$) that prevents proving strict isolated local optimality of `A15` simultaneously over **every finite-index periodic supercell** $M \in \mathrm{GL}_3(\mathbb{Z})$? And what exact $r_0$ and octree box budget do you estimate?

---

## Challenge 2 — Skeptical Stress-Test of `C6-B` (`G0-C6B` Euclidean LP Probe for `wEQ` / `Z12–Z12`)

1. **Lean 4 Unconditional Quad-Free $F \le 14$ (`KelvinFoam/QuadFreeClassification.lean`):**  
   This theorem is crisp, genuinely unconditional (dropping $f_{\ge 7} = 0$), and strengthens the entire Lean foundation (`F \in \{12, 14\} \cup \mathbb{Z}_{\ge 15}`, $(5^{13}, 7^1) = \emptyset$, and $\sum (F-12)(F-14) \ge 3 n_{15} + 8 n_{16}$).
2. **Skeptical Critique of `G0-C6B` (Local Convexity-Only Aurenhammer LPs):**  
   A free (non-periodic) 1-shell or 2-shell Euclidean convex patch containing a `Z12–Z12` shared pentagon (e.g., two dodecahedra glued on a pentagon, or a 120-cell stereographic patch) OR an equatorial `Z14` `wEQ` contact (e.g., a mildly deformed Löbell column cluster) is **locally realizable in $\mathbb{R}^3$** as a Laguerre diagram when cell volumes are unconstrained!
   - **Challenge:** Won't a pure convexity-only 1- or 2-shell Aurenhammer LP on `wEQ` or `Z12–Z12` trivially return `FEASIBLE` (giving zero Farkas proof of `H5a`)? If so, what is the **actual** mechanism that obstructs `wEQ` and `Z12–Z12` in periodic equal-volume foams — is it (a) global periodic $\mathbb{T}^3$ boundary compatibility + equal volumes (nonlinear), or (b) a stronger **combinatorial** refinement (e.g., classifying which minimal 2-shell `wEQ` patterns force doubled contacts / non-simplicity or finite spherical collapse in Lean), or (c) should `G0-C6B` be replaced by a sharper test / dropped from `C6-B`?

---

## Challenge 3 — Competing Level 3 / Non-TCP Discovery Track: Topology-Free Curved Threshold Dynamics (MBO) vs Orthorhombic / Multi-Orbit Wyckoff Sweep (`C6-D`)

Your Stage 1 rightly identified that `S16` excluded orthorhombic/monoclinic groups (`Cmmm, Immm, Pbam, Pnma, C2/c, P-1`) and `6–8`-orbit TCPs (`s^k t`, `N56`). However, notice two counter-arguments:
1. **Why Orthorhombic / Multi-Orbit TCPs May Still Be Boxed In by Law V:**  
   Every known TCP structure other than `A15` has $x_{15} > 0$ or $x_{16} > 0$, and every verified TCP obeys $\Delta S \ge +0.044\,x_{15}$ (so diluting $x_{15} \to 0$ via larger $N$ like `s^k t` only approaches `A15` from above!). Meanwhile, `C6-D`'s Arm D1 (`~60` orthorhombic + `6–8`-orbit families) is still strictly restricted to **flat Laguerre power diagrams** and **high-DOF Wyckoff spaces** where soft-sphere convergence could easily stall on `8–10` DOFs.
2. **Competing Track Not Considered in Stage 1 — Unconstrained Topology-Free Curved Foam Optimization (Volume-Constrained Esedoglu–Otto MBO / Threshold Dynamics on 3D FFT Grids):**  
   Cycles 1–5 searched almost exclusively inside **Laguerre power diagrams** (flat facets, convex cells) or **topology-locked SE** initialized from Laguerre diagrams. Yet we proved in `S15 Part A` that curvature cuts `A15`'s shear modulus $C_{44}$ by $44.5\%$ and flips the Zener ratio! Could a **completely topology-free, non-Laguerre, curved-cell-native** solver—specifically 3D FFT multi-phase Esedoglu–Otto MBO threshold dynamics with exact volume auction/projection on arbitrary oblique/triclinic grids (which is known to find Weaire–Phelan blindly from random noise, allows curved non-convex faces and unrestricted T1/T2 transitions, and has zero Wyckoff or Laguerre bias)—be a **strictly stronger, cleaner** Level 3 / non-TCP discovery probe than another Wyckoff Laguerre sweep (`C6-D`), OR should MBO run ONLY after a strict `A15` + `s10_N12` + `sigma` calibration gate, or is grid discretization noise on MBO too coarse (`~10^{-3}`) to resolve `5.2883` vs `5.2918`?
   - **Challenge:** Compare **Arm `C6-D` (Orthorhombic/multi-orbit + `P-1/C2/c` Laguerre)** vs **Track `MBO` (Topology-free 3D FFT threshold dynamics → SE extraction)** vs **Deferring both**. Be ruthless about signal-to-noise, resolution, and Level 3 prior probability!

---

## Challenge 4 — Engineering Risk vs Value Inside `C6-C` (Bernstein Bézier Quartic Intersection Audit vs Spectral Closure)

In `C6-C`, you proposed three tasks:
1. `%.17g` exact reload + exact mass/normal-weighted translation-subspace projection ($\|P_{\text{trans}} v_i\|^2$) on `M1/r2`, `M1/r3`, `p4/r2` (discharging `V6A-4` spectral inertia cleanly).
2. Curved `N=64` ($2\times 2\times 2$) `eigenprobe 0` + Ritz (testing `H3` AND directly testing Law I's prediction that curved Plateau space eliminates the soft Laguerre Aurenhammer branch at $X$!).
3. Exact 15-point Bernstein Bézier convex-hull non-intersection proof on all `13,824` degree-4 curved triangles of `a15_N8_p4_r2` (`V6A-4b`).

**Lead Critique on Item (3):**  
Adjacent curved quartic triangles in `a15_N8_p4_r2` share curved edges and $120^\circ$ triple-junction vertices; near curved borders, the convex hulls of adjacent (and even 1-ring neighboring) Bézier patches **inevitably overlap** at shared boundaries and require delicate singular-boundary exclusion + parametric de Casteljau splitting. Meanwhile, we **already have** a pure-rational `[P]` certified zero-intersection periodic PL embedding of `A15` (`M1/r4 = 5.28834731315`, `C001/C032`), and `p4/r2` is a smooth numerical continuum benchmark (`[V]`), not a new Level 4 record candidate.
- **Challenge:** Should we **drop** the heavy quartic Bézier intersection prover (Item 3) and keep `C6-C` laser-focused on Items (1) and (2) (plus verifying whether `A15` curved `N=64` has strictly positive non-translation spectrum matching the transverse shear acoustic branch, and verifying the `p4/r2` vs `p4/r3` curved strain convergence)? Or is there a clean, low-risk way to certify curved `p4` non-intersection (e.g., via certified normal-graph / injective collar around `M1/r4`)?

---

## Challenge 5 — Converged Cycle 6 Execution Portfolio

Based on Challenges 1–4, please reply with:
1. Direct, honest technical responses to Challenges 1–4 (concede where a Stage 1 proposal has a flaw or low ROI; defend with mathematics where your Stage 1 point holds).
2. A **converged, prioritized Cycle 6 Spec Portfolio** (target **3 crisp specs**: e.g., `S17`, `S18`, `S19`) with exact scope boundaries, fail-fast `G0` gates, pass/kill criteria, and honest `[P]` vs `[V]` target labels so we can log `D7_decision_summary.md` and lock Cycle 5 cleanly.

Write your Stage 2 reply to `docs/debates/D7_stage2_carbon_reply.md` and report back via `worker_done` / reply.
