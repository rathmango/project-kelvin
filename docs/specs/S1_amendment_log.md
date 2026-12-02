# Spec S1 Post-Hoc Amendment & Deviation Log (`assay` I4.b / V1 Correction R8)

- **Parent Spec:** `docs/specs/S1_baseline_reproduction.spec.md` (sealed at commit `0699b17`, left unmodified per `assay` I7.b)
- **Audit Reference:** `docs/verifications/V1_baselines_audit.md` (Claude Code Opus `xhigh`, `L3` PASS on G1.1–G1.5, conditional on R1–R8)
- **Date (UTC):** 2026-12-02

## Logged Deviations from Sealed Spec S1 §4

1. **Relaxation & Convergence Metric (R1, §5.1):**
   - Spec S1 §4 wrote `g 50; hessian_seek; hessian; hessian; hessian;` repeated until $|\Delta A_{\text{int}}| < 10^{-13}$.
   - Actual script `reproduce_baselines.py` explicitly enabled `hessian_normal on; check_increase off;`, used `g 40/30/20` (decreasing with level), `hessian_seek`, two `hessian` calls, an 8-iteration capped polish loop (`g 10; hessian_seek; hessian`), and one final `hessian`.
   - Crucially (V1 §3.1), `last_normal_hessian_dA` (previously misnamed `last_dA`) measures **normal-direction Newton convergence only**, not full tangential vertex minimization; the 8-iteration cap was hit on 4 coarse levels (`Kelvin M2 r1`, `WP M1 r0`, `WP M1 r1`, `WP M2 r0`), none of which entered the finest Richardson pairs. As V1 demonstrated, unconstrained tangential relaxation on coarse M1/M2 meshes is numerically pathological (triangle degeneration / quadrature exploitation), making the normal-Newton protocol the safe discretization family.
2. **M2 Initialization (V1 §5.2):**
   - `reproduce_baselines.py` performed `g 10; M 2;` at `r = 0` before switching to quadratic mode so initial Voronoi volumes equalized cleanly prior to quadratic refinement. Benign; logged here for completeness.
3. **Finest Upper-Bound Mesh Exports (R6, V1 §5.3):**
   - Spec S1 §4 specified exporting `.dmp` at `r = 3`. The finest linear upper-bound meshes (`kelvin_M1_r5.dmp`, `weaire_phelan_M1_r4.dmp`) were added to `reproduce_baselines.py` exports (gitignored via `*.dmp`, with SHA-256 checksums recorded in `S1_baselines_results.json`) and independently verified in V1 §2.2 (zero self-intersections, vol rel err $\le 1.2\times 10^{-15}$).
4. **Extrapolation & Bound Semantics (R2, R3, R4):**
   - **Locked Continuum Estimates (Opus V1 §6):**
     - Kelvin (`twointor.fe`): $S_{\text{cell}} = 5.30627602 \pm 10^{-8}$ (central `5.306276020`, Lagrange $p=6$ r3 = `5.306276020266`; verified admissible PL upper bound `5.306285973371` at M1 r5).
     - Weaire–Phelan (`phelanc.fe`): $S_{\text{cell}} = 5.28833899 \pm 10^{-8}$ (central `5.288338993`, Lagrange $p=5$ r3 = `5.288338993177`; verified admissible PL upper bound `5.288347313140` at M1 r4).
   - Kelvin M2 is pre-asymptotic ($p_{\text{obs}} = 5.05 / 1.26 / 3.64$), so $O(h^4)$ is not claimed for Kelvin; M1-only extrapolation carries $\sim 1.3\times 10^{-7}$ uncertainty.
   - M1 PL areas are verified admissible-partition upper bounds (modulo IEEE-754 float64 coordinate rounding and `[E]` local-minimality basin assumption for the specific continuum foam); M2 values are **non-bounds** due to quadrature approximation; **no rigorous lower bound exists** for either baseline.
   - **Locked Record-Claim Criterion (all future cycles):** A candidate beats Weaire–Phelan only if (1) its independently verified embedded equal-volume PL upper bound is strictly $< 5.28833898$, and (2) its like-for-like continuum estimate (verified with high-order quadrature / Lagrange check) is strictly $< 5.28833899$.
