# Project Kelvin — Equal-Volume 3D Foam Area Minimization

**Researcher:** Mingyu Jeong ([ORCID: 0009-0004-7781-2004](https://orcid.org/0009-0004-7781-2004))

Independent mathematical, computational, and formal-combinatorial research on the classical **three-dimensional Kelvin problem**: partitioning $\mathbb{R}^3$ into equal-volume cells while minimizing total interfacial surface area per unit volume ($S_{\text{cell}} = 2 A_{\text{interfaces}} / N$ at unit cell volume).

> **Status Disclaimer:** The three-dimensional Kelvin problem—and specifically whether Weaire–Phelan (`A15`, $S_{\text{cell}} \approx 5.28833899$) is globally optimal—remains **open**. None of the structures in this repository beats Weaire–Phelan. Every claim below separates **exact proofs (`[P]`)** from **independently audited high-precision numerical equilibria (`[V]`)**.

---

## Paper 1 Headline Results (Frozen Cycle 3A Baseline — [`paper/main.tex`](paper/main.tex))

1. **Exact Pure-Rational Periodic PL Space-Partition Upper Bounds (`[P]`):**
   A zero-dependency exact-rational Python certifier (`fractions.Fraction` only; independently re-proved from scratch in [`docs/verifications/V4A_cycle3a_audit.md`](docs/verifications/V4A_cycle3a_audit.md) with `5/5` adversarial corruption rejections) proves the existence of exact unit-volume ($V(C_i) \equiv 1 \in \mathbb{Q}$), gap-free, overlap-free (covering multiplicity $w \equiv 1$ a.e., zero improper rational intersections across exhaustively certified $\mathbb{Z}^3$ shift boxes) periodic piecewise-linear partitions of $\mathbb{R}^3$ with certified area upper bounds:

   | Structure | $N$ | Mesh | Exact Rational PL Upper Bound `[P]` | Converged Continuum `Lagrange` `[V]` | Witness Bundle (`structures/certificates/`) |
   | :--- | :---: | :---: | :---: | :---: | :--- |
   | **Weaire–Phelan (`A15`)** | 8 | $r=4$ | $\le \mathbf{5.288347313148799}$ | $5.28833899 \pm 10^{-8}$ | `weaire_phelan_r4_cert.json.gz` |
   | **`s10_N12_f13_0_stressfree`** (Non-TCP) | 12 | $r=3$ | $\le \mathbf{5.303315769628412}$ | $\mathbf{5.3032499 \pm 10^{-7}}$ | `s10_N12_f13_0_stressfree_r3_cert.json.gz` |
   | **`s6_P42a_curvedopt`** (`P42a-rec`, $C2/c$) | 14 | $r=3$ | $\le \mathbf{5.303441032970862}$ | $5.3033682 \pm 5\times 10^{-7}$ | `s6_P42a_curvedopt_r3_cert.json.gz` |
   | **Kelvin (`BCC`)** | 2 | $r=5$ | $\le \mathbf{5.306285973407985}$ | $5.30627602 \pm 10^{-8}$ | `kelvin_r5_cert.json.gz` |

2. **Stress-Free Primitive 12-Cell Non-TCP Kelvin Counterexample (`[V]`):**
   `s10_N12_f13_0_stressfree` ($N=12$, centrosymmetric $P\bar{1}$ within $3\times 10^{-5}$, inventory `1×Z12(0,12,0) + 2×Z13_iso_0(1,10,2) + 4×Z14(0,12,2) + 5×Z14(2,8,4)`, $\langle F \rangle = 13.6667$) is numerically locally stable in the audited model (`r3` Ritz gap $+3.724\times 10^{-3}$ above 3 translations) and strain-stable (positive-definite 5D strain Hessian `1.49–1.80`, remaining strain gain `9.0×10⁻⁹`), lying **`-3.0261×10⁻³`** (`-0.0570%`) below Kelvin and **`-1.183×10⁻⁴ ± 6×10⁻⁷`** (nearly `200×` the combined numerical discretization/replay budget) below our $C2/c$ reconstruction of Gabbrielli (2009) `P42a`. To our knowledge, it is the lowest-area verified stable non-TCP periodic equal-volume foam (it does not beat Weaire–Phelan or numerous TCP foams).

3. **Zero-Dependency Lean 4 Formalization (`v4.36.0`, Palomar-Compatible — Strictly Combinatorial Scope `[P]`):**
   15 compared theorems in [`Challenge.lean`](Challenge.lean) / [`Solution.lean`](Solution.lean) across [`KelvinFoam/Z13Unique.lean`](KelvinFoam/Z13Unique.lean) and [`KelvinFoam/Z13Halo.lean`](KelvinFoam/Z13Halo.lean) (zero external dependencies, zero `sorry` in `Solution`, zero `native_decide`, constructive axioms `[propext, Quot.sound]` only, accepted by **six checkers in total** via `lake comparator --config comparator.json --paranoid`: Lean's default and paranoid checkers plus four independent reimplementations `lean4lean`, `nanoda`, `con-leche`, and `con-ron`).

4. **Audited $N=12\dots 16$ Laguerre Landscape (`S9-A`, `[V]`):**
   Bit-reproducible 936-start `L-BFGS-B + basin-hopping` Laguerre campaign (`2,281` local minima, `153` persisted deduplicated triangle-free topologies $\le 5.342$, `22` Surface Evolver relaxations) screened by a zero-parameter nullspace-PSD modified-Newton KKT curved-relaxation surrogate ($\rho_\Delta = 0.9286$, $\text{MAE} = 1.44\times 10^{-3}$), finding zero non-FK Laguerre-seeded basins below `5.3000`.

---

## Verified Compared Lean 4 Theorems (`Challenge.lean` / `Solution.lean` / `comparator.json`)

> **Strict Palomar Scope Separation:** The Lean 4 formalization and Palomar submission (`Challenge.lean`, `Solution.lean`, `comparator.json`, `formalization.yaml`) cover **exclusively** the 15 pure-alphabet combinatorial theorems below over $\mathcal{A}_{\mathrm{pure}} = \{Z_{12}(0,12,0), Z_{13,\mathrm{iso}_0}(1,10,2), Z_{14}(0,12,2)\}$. Python exact-rational PL upper bounds (`structures/certificates/*.json.gz`), Surface Evolver continuum/Ritz/strain computations, `plantri 5.5` external completeness validation, and Laguerre optimization runs are verified **outside Lean** and are **not** claimed as Palomar-verified theorems.

| Theorem | Module | Axioms | Statement Summary |
| :--- | :--- | :--- | :--- |
| `KelvinFoam.z13_iso_0_valid` | `Z13Unique.lean` | `[propext]` | `Z13_iso_0` is a valid simple 3-connected planar triangulation on 13v with degrees `(4^1, 5^10, 6^2)`. |
| `KelvinFoam.z13_iso_0_quad_ring` | `Z13Unique.lean` | `[]` | Neighbor degrees around the unique quad vertex are `[5, 6, 5, 6]`. |
| `KelvinFoam.z13_iso_0_aut_order` | `Z13Unique.lean` | `[propext]` | Rooted-code match count `autCountAtQuad Z13_iso_0 0 = 4` (identifying this count with abstract `|Aut(Z13_iso_0)| = 4` rests on 3-connected planar-map rigidity outside Lean). |
| `KelvinFoam.z13_disk_peeling_unique` | `Z13Unique.lean` | `[propext]` | Exhaustive 4-wheel disk-peeling run for `(13v: 4^1, 5^10, 6^2)` terminates with zero fuel exhaustion yielding uniquely `Z13_iso_0`. |
| `KelvinFoam.no_12v_41_510_61` | `Z13Unique.lean` | `[propext]` | Exhaustive 4-wheel disk-peeling run for `(12v: 4^1, 5^10, 6^1)` yields empty `some []`. |
| `KelvinFoam.no_11v_41_510` | `Z13Unique.lean` | `[propext]` | Exhaustive 4-wheel disk-peeling run for `(11v: 4^1, 5^10)` yields empty `some []`. |
| `KelvinFoam.z13_quad_glues_to_z13` | `Z13Halo.lean` | `[propext]` | In any abstract incidence record `PureCellSimpleFoam N`, every `Z13` quad glues to a distinct `Z13` cell (`eqNbr`/`pentNbr` self-incidence and geometric foam extraction are outside Lean). |
| `KelvinFoam.foam_z13_dimer_twisted_and_forbids_z12` | `Z13Halo.lean` | `[propext, Quot.sound]` | Every `Z13` dimer is `90°`-twisted and excludes `Z12` from all 4 equatorial neighbors. |
| `KelvinFoam.z13_cell_z12_pents_le_8` | `Z13Halo.lean` | `[propext, Quot.sound]` | Derived per-cell bridge: every `Z13` cell has at most 8 `Z12`-touching pentagons. |
| `KelvinFoam.foam_z13_halo_pent_cap_derived` | `Z13Halo.lean` | `[propext, Quot.sound]` | Derived global bridge: `totalZ13toZ12Pents <= 8 * countZ13`. |
| `KelvinFoam.exact_hexagon_balance` | `Z13Halo.lean` | `[propext, Quot.sound]` | Exact double-counting-free hexagon balance `n14 + e13_13_hex = n13 + e14_14_hex`. |
| `KelvinFoam.strict_ring_n14_ge_n13` | `Z13Halo.lean` | `[propext, Quot.sound]` | Strict-ring (`e13_13_hex = 0`) inequality `n13 <= n14`. |
| `KelvinFoam.global_z12_pentagon_discharging_unconditional` | `Z13Halo.lean` | `[propext, Quot.sound]` | Arithmetic discharging bound `12 * n12 <= 2 * e12_12_pent + 8 * n13 + 12 * n14` in the separate accounting record `PureFoamFaceAccounting` (`z13_halo_pent_cap` is a premise field; no functor from `PureCellSimpleFoam` is formalized). |
| `KelvinFoam.global_z12_pentagon_discharging_strict_ring` | `Z13Halo.lean` | `[propext, Quot.sound]` | Arithmetic sharpened discharging bound `12 * n12 <= 2 * e12_12_pent + 6 * n13 + 12 * n14` in `PureFoamFaceAccounting` under the separate cross-type pentagon premise `e13_14_pent >= 2 * n13` (distinct from `e13_13_hex = 0`, which alone does not imply this inequality). |
| `KelvinFoam.strict_ring_zero_z12_mean_faces` | `Z13Halo.lean` | `[propext, Quot.sound]` | Strict-ring (`e13_13_hex = 0`) cross-multiplied mean-face bound `27 * (n13 + n14) <= 2 * (13 * n13 + 14 * n14)` (giving `⟨F⟩ >= 13.5` on nonempty cores). |

---

## Reproducibility & Verification Commands

### 1. Lean 4 Formalization & 6-Checker Palomar Verification (`~15 seconds`, zero Mathlib)
```bash
# Build KelvinFoam, Challenge, and Solution on Lean v4.36.0
lake build

# Verify all 15 theorems across six accepting checkers in total (Linux with bwrap; add --inadvisably-no-sandbox on macOS)
lake comparator --config comparator.json --paranoid
```

### 2. Independent Exact-Rational PL Upper-Bound Re-Verification (Zero External Libraries)
```bash
# Replay all six pure-rational periodic PL witness bundles in structures/certificates/*.json.gz
python3 experiments/scripts/certify_rational_pl_foam.py --verify-only
```

### 3. Manuscript Compilation & Figure Regeneration
```bash
# Verify citations, cross-references, syntax, and all 38 headline values against frozen Cycle 3A JSONs
python3 paper/scripts/verify_paper.py

# Regenerate all 4 multi-panel publication figures (requires numpy, scipy, matplotlib)
python3 paper/scripts/generate_figures.py

# Compile paper/main.pdf via Tectonic (or pdfLaTeX + BibTeX)
cd paper && tectonic main.tex
```

### 4. Interactive 3D Foam Viewer & Record Dashboard
```bash
python3 dashboard/build_manifest.py
python3 -m http.server 8765 --directory dashboard
# Open http://localhost:8765 in a browser
```

---

## Repository Layout, Provenance & License

- `Challenge.lean`, `Solution.lean`, `KelvinFoam/`, `comparator.json`, `formalization.yaml` — Palomar-compatible Lean 4 (`v4.36.0`) formalization (15 compared theorems).
- `paper/` — Complete Paper 1 manuscript (`main.tex`, `main.pdf`, `main.bbl`, `references.bib`, `figures/`), verification script, and submission packages (`paper/release/`).
- `structures/certificates/` — Six self-contained pure-rational periodic PL upper-bound witness bundles (`.json.gz`).
- `structures/baselines/`, `structures/candidates/` — Official Brakke `.fe` baselines (`twointor.fe`, `phelanc.fe`), candidate `.fe` files, and unwrapped 3D cell meshes.
- `experiments/` — Reproducible simulation, optimization, certification, and analysis scripts & raw JSON outputs.
- `docs/debates/` — Logged Two-Stage Unanchored Abduction debates (`D1`–`D5`).
- `docs/verifications/` — Independent adversarial audit reports (`V1`–`V4B`).
- `docs/specs/` — Sealed pre-registered experimental specifications and amendment logs.
- `docs/RESEARCH_PROTOCOL.md` — Multi-agent research governance protocol and Publication–Research Context Firewall.
- **License:** [Apache-2.0](LICENSE) · **Citation:** [`CITATION.cff`](CITATION.cff)
