# Project Kelvin — Equal-Volume 3D Foam Area Minimization

**Researcher:** Mingyu Jeong (Independent Researcher, South Korea · [ORCID: 0009-0004-7781-2004](https://orcid.org/0009-0004-7781-2004))

**Paper 3 preprint (`v2.0.0`, tag `v3.1.0-paper3`)** · [Existence and Quantitative Local Minimality of the Weaire–Phelan Foam on a Fixed Cubic Torus](paper3_v2/README.md) · [Manuscript (`72 pp.`)](paper3_v2/main.pdf) · [Zenodo `10.5281/zenodo.25474964`](https://doi.org/10.5281/zenodo.25474964) · [GitHub Release `v3.1.0-paper3`](https://github.com/rathmango/project-kelvin/releases/tag/v3.1.0-paper3). Replaces and supersedes `v1.0.0` ([`paper3/`](paper3/README.md), [`10.5281/zenodo.25240201`](https://doi.org/10.5281/zenodo.25240201), [`v3.0.0-paper3`](https://github.com/rathmango/project-kelvin/releases/tag/v3.0.0-paper3)) with rebuilt 224-bit Arb and exact FLINT proofs (frozen baseline `13c6db9`, verified on macOS ARM64, macOS x86-64, and Docker `linux/amd64`). Preprint; not peer reviewed.

> **Latest Flagship Release (`v2.0.0-paper2`, Paper 2):** *Certified Multi-Cell Laguerre Local Optimality, Kernel-Checked Universal-Cover Rigidity, and Point-Defect Spectroscopy of the Weaire–Phelan (`A15`) Foam* (19 pp., 7 compared Lean 4 theorems in isolated [`formalization_a15/`](formalization_a15/), 291-line zero-dependency `Challenge.lean`, zero `sorry`).
> - **Preprint (Hexagon):** https://hexagonmath.org/2612.00384 ([PDF](https://hexagonmath.org/pdf/2612.00384v1))
> - **Official Palomar Registry Entry (`PALOMAR-2026-12-03-000070`):** https://palomar-registry.org/entry.html?id=PALOMAR-2026-12-03-000070&version=1
> - **Archival Snapshot (Zenodo):** https://doi.org/10.5281/zenodo.24779921
> - **Code & Release Assets:** [`v2.0.0-paper2`](https://github.com/rathmango/project-kelvin/tree/v2.0.0-paper2) · [GitHub Release](https://github.com/rathmango/project-kelvin/releases/tag/v2.0.0-paper2)
> - **Companion Releases:** Paper 1 `v1.1.0` ([Zenodo `10.5281/zenodo.24779895`](https://doi.org/10.5281/zenodo.24779895) · [GitHub Release `v1.1.0-paper1`](https://github.com/rathmango/project-kelvin/releases/tag/v1.1.0-paper1)) · Group 4 Technical Note `v1.0.0` ([Zenodo `10.5281/zenodo.24779936`](https://doi.org/10.5281/zenodo.24779936))

Independent mathematical, computational, and formal-combinatorial research on the classical **three-dimensional Kelvin problem**: partitioning $\mathbb{R}^3$ into equal-volume cells while minimizing total interfacial surface area per unit volume ($S_{\mathrm{cell}} = 2 A_{\mathrm{interfaces}} / N$ at unit cell volume).

> **Status Disclaimer:** The three-dimensional Kelvin problem—and specifically whether Weaire–Phelan (`A15`, $S_{\mathrm{cell}} = 5.28833899 \pm 10^{-8}$) is globally optimal—remains **open**. None of the structures in this repository beats Weaire–Phelan. Every claim strictly separates **exact-arithmetic or kernel-checked proofs (`[P]`)**, **independently audited computations (`[V]`)**, **numerical estimates (`[E]`)**, **conditional inferences (`[C]`)**, and **unresolved gaps (`[U]`)**.

---

## Paper 2 Headline Results (`v2.0.0-paper2` — [`paper2/main.tex`](paper2/main.tex))

1. **Certified Multi-Cell Equal-Volume Laguerre Local Minimality of `A15` (`[P]`):**
   Exact-rational cubic root bracketing ($\Delta w^* = 5/4 - 2^{1/3}$), $Pm\bar{3}n$ Reynolds-projector stationarity, an exhaustive power-gap certificate ($\ge 0.4801579$), and exact-$\mathbb{Q}$ $LDL^\top$ factorizations with outward-rounded interval enclosures certify that equal-volume flat Laguerre `A15` is a **strictly isolated local minimum** of $S_{\mathrm{Lag}}$ on both:
   - the **8-cell unit cell** (26 DOF): physical reduced-Hessian lower bound $\lambda_{\min}^{\mathrm{phys}} \ge 175585783/500000000 = 0.351171566$;
   - the **64-cell $2\times 2\times 2$ supercell** (194 DOF, decomposed across all eight $\mathbb{Z}_2^3$ Bloch sectors): global intensive lower bound $17768659/1000000000 = 0.017768659$ ($0.142149272$ per 8-cell unit), governed by the three $X_{x,y,z}$ sectors whose lowest floating-point eigenmode is a twofold longitudinal Aurenhammer pseudo-gauge doublet.

2. **Curved Soap-Film Elasticity Comparison (`[V]`/`[E]`):**
   Surface Evolver `Lagrange` $p=4/r=2$ strain probes reproduce Kraynik–Reinelt's soap-film Voigt shear modulus ($\bar{\mu}_{\mathrm{KR}} = 0.8684$) to four significant digits while quantifying strong curvature shear softening relative to flat Laguerre (**$-28.9\%$** in $E_g$, **$-44.5\%$** in $T_{2g}$) and a **Zener anisotropy inversion** across unity ($A_Z: 1.22863 \to 0.95912$), with transparent disclosure of a $-6.78\times 10^{-6}$ reloaded ASCII dump drift.

3. **Zero-Dependency Lean 4 Universal-Cover Combinatorial Rigidity (`[P]`, Official [`PALOMAR-2026-12-03-000070`](https://palomar-registry.org/entry.html?id=PALOMAR-2026-12-03-000070&version=1)):**
   An isolated, zero-Mathlib Lean 4 (`v4.36.0`) project in [`formalization_a15/`](formalization_a15/) (291-line `Challenge.lean`, 7 compared theorems, zero `sorry` in `Solution`, zero `native_decide`, standard axioms `[propext, Classical.choice, Quot.sound]` only, verified across six checkers via `lake comparator --paranoid`) proves unconditional finite $1:3$ stoichiometry, hexagonal waist-belt rigidity, existence and root-determined uniqueness of a type-preserving dart-surjective chart-bijective covering `FoamHom` from infinite `A15` onto every nonempty dart-connected `{Z12, Z14}` model obeying `IsolatedZ12` and `MeridionalHexWaist`, and sharpness via an explicit dart-connected $8\times Z_{14}$ 3-cells-per-edge witness. Outside Lean (`[V]`), we verify the witness's $b_1 = 1$ homology and $K_4$ vertex links, audit $266+1$ sampled Belt-0 geometric platycosm covers across $\mathcal{G}_1,\mathcal{G}_2,\mathcal{G}_3,\mathcal{G}_4,\mathcal{G}_6$ (including a 16-cell Hantzsche–Wendt leaf), and establish an uncapped $b_1 \ge 3$ periodic zipper horizon at $N^* = 12$ ($1{,}172{,}708$ pure-$Z_{14}$ leaves with zero $b_1 \ge 3$).

4. **Stress-Free 0D Point-Defect Spectroscopy (`[V]`):**
   Across $N = 31, 33, 63, 65, 215, 217$ (`13/13` audited simple-$K_4$ PL meshes), all nine canonical vacancy and interstitial basins in `A15` incur large positive formation energies ($\Delta E_{p4} \in [+0.6904, +0.8580]$ at $N \le 65$; $\Delta E_{\mathrm{PL}} = +0.73022$ at $N = 215$, $+0.70937$ at $N = 217$) retaining 8–18 quadrilateral half-faces—consistent with Grünbaum–Motzkin's $(0,12,1)=0$ obstruction and an Eshelby shear-inclusion analogy, while leaving $\Delta E_\infty$ and untested defect topologies open (`[U]`).

### Official Palomar-Verified Lean 4 Theorems (`formalization_a15/` — `PALOMAR-2026-12-03-000070`)

> **Strict Palomar Scope Separation:** Official registration [`PALOMAR-2026-12-03-000070`](https://palomar-registry.org/entry.html?id=PALOMAR-2026-12-03-000070&version=1) covers **exclusively** the 7 combinatorial theorems in [`formalization_a15/Challenge.lean`](formalization_a15/Challenge.lean) / [`formalization_a15/Solution.lean`](formalization_a15/Solution.lean) (pinned at commit `0d6a7f0ecd7aa6afa383c17c0f65c636b94a1b05`). Exact-rational Laguerre $LDL^\top$ certificates, Surface Evolver equilibria and point-defect runs, and Python/C platycosm and zipper audits are verified outside Lean and are not claimed as Palomar-verified theorems.

| # | Declaration (`KelvinA15.A15UC.*`) | Summary |
| :-: | :--- | :--- |
| 1 | `CellCompleteFoam.unconditional_finite_a15_stoichiometry` | Every finite `CellCompleteFoam (Fin N)` obeying `IsolatedZ12` and `MeridionalHexWaist` satisfies `n14 = 3 * n12 ∧ N = 4 * n12`. |
| 2 | `unique_hex_waist_belt_p2` | Every hexagonal face under both local rules has waist-slot cycle `(wZ12, wM1, wM2, wZ12, wM1, wM2)` up to cyclic shift. |
| 3 | `a15Inf_is_valid_model_p2` | The explicit 552-dart periodic `A15` gluing `a15SigmaRaw` defines a valid `CellCompleteFoam A15Cell`. |
| 4 | `a15Inf_isolated_and_meridional_p2` | Every `CellCompleteFoam A15Cell` realizing `a15SigmaRaw` obeys both `IsolatedZ12` and `MeridionalHexWaist`. |
| 5 | `every_nonempty_connected_model_covered_by_a15Inf_p2` | Existence of a bare `FoamHom A M` from infinite `A15` onto every nonempty dart-connected target `M` obeying both rules, proved as explicit conjuncts to preserve cell types, be dart-surjective, and restrict to a bijection on every cell chart. |
| 6 | `a15Inf_covering_hom_unique_p2` | Any two `FoamHom A M` maps (for arbitrary `M`) agreeing at `a15Root` coincide on every dart. |
| 7 | `meridional_waist_sharpness_counterexample` | Sharpness of `MeridionalHexWaist` via an explicit dart-connected 8-cell pure-`Z14` 3-cells-per-edge foam witness (`n12 = 0`, zero cell self-contacts, 2 shared face orbits per distinct pair; distinct from Löbell's 4-cells-per-edge hyperbolic manifold). |

---

## Paper 1 Headline Results (`v1.1.0-paper1` — [`paper/main.tex`](paper/main.tex))

- **Zenodo Version DOI (`v1.1.0`):** https://doi.org/10.5281/zenodo.24779895 (Concept DOI: `10.5281/zenodo.24756007`) · **GitHub Release:** [`v1.1.0-paper1`](https://github.com/rathmango/project-kelvin/releases/tag/v1.1.0-paper1)

1. **Exact Pure-Rational Periodic PL Space-Partition Upper Bounds (`[P]`):**
   A library-free exact-rational Python certifier (`fractions.Fraction` only; independently re-proved from scratch in [`docs/verifications/V4A_cycle3a_audit.md`](docs/verifications/V4A_cycle3a_audit.md) with `5/5` adversarial corruption rejections) proves exact unit-volume ($V(C_i) \equiv 1 \in \mathbb{Q}$), gap-free, overlap-free periodic piecewise-linear upper bounds:

   | Structure | $N$ | Mesh | Exact Rational PL Upper Bound `[P]` | Converged Continuum `Lagrange` `[V]` | Witness Bundle (`structures/certificates/`) |
   | :--- | :---: | :---: | :---: | :---: | :--- |
   | **Weaire–Phelan (`A15`)** | 8 | $r=4$ | $\le \mathbf{5.288347313148799}$ | $5.28833899 \pm 10^{-8}$ | `weaire_phelan_r4_cert.json.gz` |
   | **`s10_N12_f13_0_stressfree`** (Non-TCP) | 12 | $r=3$ | $\le \mathbf{5.303315769628412}$ | $\mathbf{5.3032499 \pm 10^{-7}}$ | `s10_N12_f13_0_stressfree_r3_cert.json.gz` |
   | **`s6_P42a_curvedopt`** (`P42a-rec`, $C2/c$) | 14 | $r=3$ | $\le \mathbf{5.303441032970862}$ | $5.3033682 \pm 5\times 10^{-7}$ | `s6_P42a_curvedopt_r3_cert.json.gz` |
   | **Kelvin (`BCC`)** | 2 | $r=5$ | $\le \mathbf{5.306285973407985}$ | $5.30627602 \pm 10^{-8}$ | `kelvin_r5_cert.json.gz` |

2. **Stress-Free Primitive 12-Cell Non-TCP Kelvin Counterexample (`[V]`):**
   `s10_N12_f13_0_stressfree` ($N=12$, centrosymmetric $P\bar{1}$ within $3\times 10^{-5}$, inventory `1×Z12(0,12,0) + 2×Z13_iso_0(1,10,2) + 4×Z14(0,12,2) + 5×Z14(2,8,4)`, $\langle F \rangle = 13.6667$) is numerically locally stable (`r3` Ritz gap $+3.724\times 10^{-3}$ above 3 translations) and strain-stable (positive-definite 5D strain Hessian `1.49–1.80`, remaining strain gain `9.0×10⁻⁹`), lying **`-3.0261×10⁻³`** (`-0.0570%`) below Kelvin and **`-1.183×10⁻⁴ ± 6×10⁻⁷`** below our $C2/c$ reconstruction of Gabbrielli (2009) `P42a` (while not beating Weaire–Phelan or numerous TCP foams).

3. **Locally Verified Companion Lean 4 Formalization (`Challenge.lean` / `Solution.lean` / `KelvinFoam/`, `[P]`):**
   15 compared combinatorial theorems over $\mathcal{A}_{\mathrm{pure}} = \{Z_{12}(0,12,0), Z_{13,\mathrm{iso}_0}(1,10,2), Z_{14}(0,12,2)\}$ (`v4.36.0`, zero external dependencies, zero `sorry`, zero `native_decide`, constructive axioms `[propext, Quot.sound]` only, passing six checkers locally via `lake comparator --config comparator.json --paranoid`). *(Note: This root Paper 1 formalization is a locally verified companion artifact and is not registered on the Palomar Registry; official Palomar registration `PALOMAR-2026-12-03-000070` belongs specifically to Paper 2's `formalization_a15/`.)*

4. **Audited $N=12\dots 16$ Laguerre Landscape (`S9-A`, `[V]`):**
   Bit-reproducible 936-start `L-BFGS-B + basin-hopping` Laguerre campaign (`2,281` local minima, `153` persisted deduplicated triangle-free topologies $\le 5.342$, `22` Surface Evolver relaxations) screened by a zero-parameter nullspace-PSD modified-Newton KKT curved-relaxation surrogate ($\rho_\Delta = 0.9286$, $\mathrm{MAE} = 1.44\times 10^{-3}$), finding zero non-FK Laguerre-seeded basins below `5.3000`.

---

## Companion Group 4 Archival Technical Note (`paper2_note/main.tex`)

- **Zenodo Version DOI (`v1.0.0`):** https://doi.org/10.5281/zenodo.24779936 (7 pp., archived alongside `v2.0.0-paper2`)
- Documents non-`A15` companion datasets from Cycles 3B–5: exact-rational non-Laguerre 4D lifting certificates, independent verification of Kim's `N56` ($N_{\mathrm{prim}} = 38$) TCP foam, and a blind-$\sigma$-calibrated 178-family Wyckoff soft-sphere survey.

---

## Reproducibility & Verification Commands

### 1. Paper 2 Lean 4 Formalization & 6-Checker Verification (`formalization_a15/`, zero Mathlib)
```bash
cd formalization_a15
lake build
lake comparator --config comparator.json --paranoid   # add --inadvisably-no-sandbox on macOS
```

### 2. Paper 2 Exact-Rational `A15` Laguerre $LDL^\top$ & Manuscript Audit
```bash
python3 experiments/scripts/verify_s15_rational_ldl.py
python3 paper2/scripts/verify_paper2.py
```

### 3. Paper 1 Lean 4 Companion Suite, Exact-Rational PL Certifier & Manuscript Audit
```bash
lake build
lake comparator --config comparator.json --paranoid   # add --inadvisably-no-sandbox on macOS
python3 experiments/scripts/certify_rational_pl_foam.py --verify-only
python3 paper/scripts/verify_paper.py
```

### 4. Interactive 3D Foam Viewer & Record Dashboard
```bash
python3 dashboard/build_manifest.py
python3 -m http.server 8765 --directory dashboard
# Open http://localhost:8765 in a browser
```

---

## Repository Layout, Provenance & License

- `formalization_a15/` — Isolated zero-dependency Lean 4 (`v4.36.0`) formalization for Paper 2 (7 compared theorems, official Palomar Registry entry [`PALOMAR-2026-12-03-000070`](https://palomar-registry.org/entry.html?id=PALOMAR-2026-12-03-000070&version=1)).
- `paper2/` — Complete Paper 2 manuscript (`main.tex`, `main.pdf`, `references.bib`, `figures/`), verification script, and release metadata.
- `paper2_note/` — Companion Group 4 Archival Technical Note (`main.tex`, `main.pdf`, `references.bib`).
- `paper/` — Complete Paper 1 (`v1.1.0`) manuscript (`main.tex`, `main.pdf`, `references.bib`, `figures/`), verification script, and release metadata.
- `Challenge.lean`, `Solution.lean`, `KelvinFoam/`, `comparator.json` — Locally verified companion Lean 4 (`v4.36.0`) formalization for Paper 1 (15 compared theorems).
- `structures/certificates/` — Six self-contained pure-rational periodic PL upper-bound witness bundles (`.json.gz`).
- `structures/baselines/`, `structures/candidates/` — Official Brakke `.fe` baselines (`twointor.fe`, `phelanc.fe`), candidate `.fe` files, and unwrapped 3D cell meshes.
- `experiments/` — Reproducible simulation, optimization, certification, and analysis scripts & raw JSON outputs.
- `docs/debates/` — Logged Two-Stage Unanchored Abduction debates (`D1`–`D7`).
- `docs/verifications/` — Independent adversarial audit reports (`V1`–`V6`) and local Palomar preflight logs.
- `docs/specs/` — Sealed pre-registered experimental specifications and amendment logs.
- **License:** [Apache-2.0](LICENSE) · **Citation:** [`CITATION.cff`](CITATION.cff)
