# Project Kelvin (`formalization_a15`): Kernel-Checked Universal-Cover Combinatorial Rigidity of the Weaire–Phelan (`A15`) Foam

**Author:** Mingyu Jeong ([ORCID: 0009-0004-7781-2004](https://orcid.org/0009-0004-7781-2004))  
**License:** [Apache-2.0](../LICENSE)  
**Toolchain:** Lean 4 `v4.36.0` (zero external dependencies; pure Lean core `Init` only)

This directory is a self-contained selected Lean 4 project (`formalization_a15/`) formalizing the combinatorial universal-cover rigidity of the Weaire–Phelan (`A15`) foam structure over the pure two-cell Frank–Kasper alphabet $\{Z_{12}(0,12,0), Z_{14}(0,12,2)\}$.

---

## Mathematical Motivation and Exact Scope

In the tetrahedrally close-packed (TCP) / Frank–Kasper foam literature (Frank & Kasper 1958, 1959; Weaire & Phelan 1994; Dutour Sikirić, Delgado-Friedrichs & Deza 2010), the Weaire–Phelan (`A15`, $Pm\bar{3}n$) foam is built exclusively from $Z_{12}(0,12,0)$ pentagonal dodecahedra and $Z_{14}(0,12,2)$ hexagonal barrels in exact $1:3$ ratio, organized along orthogonal $-72^\circ$ major-skeleton disclination columns threading antipodal hexagonal faces of $Z_{14}$ cells.

This formalization models an arbitrary (finite or infinite, not assumed periodic or distinct-neighbor cell-simple) orientable simple 3-manifold foam over $\{Z_{12}(0,12,0), Z_{14}(0,12,2)\}$ as a **combinatorial dart complex** `CellCompleteFoam C`: each cell $c : C$ carries the exact 60-dart ($Z_{12}$) or 72-dart ($Z_{14}$) oriented boundary map (`nextD`, `prevD`, `tau`), glued across faces by a fixed-point-free, face-orientation-reversing, degree-preserving involution `sigma` satisfying the 3-cells-per-edge Plateau triple-line cycle $(\tau \circ \sigma)^3 = \mathrm{id}$.

Under two purely local combinatorial hypotheses motivated by Frank–Kasper disclination geometry—
1. `IsolatedZ12`: no $Z_{12}$ cell shares a face with another $Z_{12}$ cell;
2. `MeridionalHexWaist`: no equatorial $Z_{14}$ waist edge (`wEq`) borders a $Z_{14}\text{–}Z_{14}$ hexagonal face—

the 7 compared theorems in [`Challenge.lean`](Challenge.lean) / [`Solution.lean`](Solution.lean) establish complete local-to-global combinatorial universal-cover rigidity **from** the infinite periodic `A15` dart complex (`a15SigmaRaw` on $\mathbb{Z}^3 \times \mathrm{Fin}\,8$) **onto** every nonempty dart-connected target model `M` satisfying `IsolatedZ12` and `MeridionalHexWaist`, together with sharpness of `MeridionalHexWaist`.

> **Strict Scope Separation:**
> - **Inside this Lean 4 formalization:** Exclusively the 7 combinatorial theorems listed below (`0 sorry` in `Solution`, `0 native_decide`, standard Lean axioms `[propext, Classical.choice, Quot.sound]` only).
> - **Formalization boundaries:** Bare `FoamHom A M` is a dart map commuting with the four dart operators (`nextD`, `prevD`, `tau`, `sigma`); Theorem 5 separately proves that the constructed homomorphism from `A15` to any nonempty dart-connected target `M` satisfying `IsolatedZ12` and `MeridionalHexWaist` preserves cell types, is surjective on darts, and restricts to a bijection on every cell chart (not Mathlib's topological `IsCoveringMap` or a Euclidean metric realizability proof). Theorem 6 proves root-determined uniqueness for any two `FoamHom A M` maps agreeing at `a15Root` without requiring either target predicate. Matching `a15SigmaRaw` to the Euclidean $Pm\bar{3}n$ Laguerre foam is verified outside Lean (`V6A`).
> - **Outside this Lean 4 formalization:** Companion exact-rational Laguerre Hessian `LDL^T` certificates, Surface Evolver curved shear/stability and 0D point-defect computations, and Python/C Bieberbach quotient and $N \le 12$ periodic zipper enumerations in [`../paper2/main.tex`](../paper2/main.tex) are verified outside Lean and are **not** claimed as Palomar-verified results.

---

## Verified Compared Theorems (`Challenge.lean` / `Solution.lean` / `comparator.json`)

| # | Declaration (`KelvinA15.A15UC.*`) | Summary |
| :-: | :--- | :--- |
| 1 | `CellCompleteFoam.unconditional_finite_a15_stoichiometry` | Every finite `CellCompleteFoam (Fin N)` satisfying `IsolatedZ12` and `MeridionalHexWaist` obeys `n14 = 3 * n12 ∧ N = 4 * n12`. |
| 2 | `unique_hex_waist_belt_p2` | Every hexagonal face in any `CellCompleteFoam` satisfying `IsolatedZ12` and `MeridionalHexWaist` has waist-slot cycle `(wZ12, wM1, wM2, wZ12, wM1, wM2)` up to cyclic shift. |
| 3 | `a15Inf_is_valid_model_p2` | The explicit 552-dart periodic `A15` gluing `a15SigmaRaw` defines a valid `CellCompleteFoam A15Cell`. |
| 4 | `a15Inf_isolated_and_meridional_p2` | Every `CellCompleteFoam A15Cell` realizing `a15SigmaRaw` satisfies both `IsolatedZ12` and `MeridionalHexWaist`. |
| 5 | `every_nonempty_connected_model_covered_by_a15Inf_p2` | From any `CellCompleteFoam A15Cell` realizing `a15SigmaRaw` to every nonempty dart-connected target `M` satisfying `IsolatedZ12` and `MeridionalHexWaist`, existence of a `FoamHom A M` proved separately to preserve cell types, be dart-surjective, and restrict to a bijection on each cell chart. |
| 6 | `a15Inf_covering_hom_unique_p2` | Any two `FoamHom A M` maps (for arbitrary `M`, requiring neither target predicate) agreeing at `a15Root` coincide on every dart. |
| 7 | `meridional_waist_sharpness_counterexample` | Existence of a dart-connected 8-cell pure-`Z14` `CellCompleteFoam (Fin 8)` (`n12 = 0`, hence **vacuously** satisfying `IsolatedZ12` while violating `n14 = 3 * n12`) that violates `MeridionalHexWaist`, has zero cell self-contacts (`(M.sigma d).1 ≠ d.1`), and has every pair of distinct cells sharing exactly 2 distinct face orbits (`sharedZ14Faces M c1 c2 = 2`, failing distinct-neighbor cell simplicity). This 3-cells-per-edge (`(tau o sigma)^3 = id`) foam complex is distinct from Löbell's (1931) 4-cells-per-edge right-angled hyperbolic 3-manifold (its $H_1 = \mathbb{Z}$, $b_1 = 1$ homology and full $K_4$ vertex links are verified separately outside Lean in `V5A-2`). |

---

## Reproducibility & 6-Checker Verification

```bash
cd formalization_a15

# Build KelvinA15, Challenge, and Solution on Lean v4.36.0 (zero external dependencies)
lake build

# Verify all 7 compared theorems across six checkers in total via lake comparator
# (Lean default, Lean paranoid, plus four independent reimplementations:
#  lean4lean, nanoda, con-leche, and con-ron; add --inadvisably-no-sandbox on macOS)
lake comparator --config comparator.json --paranoid
```

## Module Layout

- `Challenge.lean` — Minimal, zero-import specification (< 300 lines, < 32 KiB) declaring all definitions and the 7 compared theorem statements.
- `Solution.lean` — Entrypoint re-exporting the proved bridge (`KelvinA15.A15Bridge`).
- `KelvinA15/A15NoZ12Z12Rigidity.lean` — Prototype dart tables, waist-class classification, and hexagonal belt rigidity.
- `KelvinA15/A15UniversalCoverData.lean` — Compact balanced binary trees (`BTree`) encoding the 552-dart periodic `A15` chart, automorphism tables, and homotopy rewrite certificates.
- `KelvinA15/A15UniversalCover.lean` — `CellCompleteFoam`, antipodal $4_2$-screw forcing, and unconditional finite `1:3` stoichiometry (`unconditional_finite_a15_stoichiometry`).
- `KelvinA15/A15UniversalCoverTheorem.lean` — Soundness of homotopy rewrite certificates and constructive universal covering homomorphism $\Phi : \mathrm{A15}_\infty \to M$ with uniqueness and local cell bijectivity.
- `KelvinA15/A15Bridge.lean` — Connects `Challenge.lean`'s lightweight `a15SigmaRaw` array representation to `a15Inf` and constructs the explicit dart-connected 8-cell `pureZ14Foam8 : CellCompleteFoam (Fin 8)` witness for Theorem 7.
