# PROJECT KELVIN — Autonomous Mathematical Discovery Brief

## 1. Mathematical Problem Statement

Partition three-dimensional Euclidean space $\mathbb{R}^3$ into cells satisfying:

1. **Space-filling:** Cells tile $\mathbb{R}^3$ completely without gaps or overlaps.
2. **Equal volume:** Every cell has identical volume (normalized to $V = 1$).
3. **Unrestricted cell shapes:** Cells need not be congruent; multiple distinct cell geometries are permitted.
4. **Area minimization:** Minimize total interfacial surface area per unit volume (equivalently, average surface area per unit-volume cell, counting each shared interface once per adjacent cell under the standard unit-volume normalization, or equivalently half that value for unshared foam interfacial area — **explicitly document and standardize the convention on every measurement**).

### Classical Benchmarks (Shared-Face Convention, $V = 1$ per cell; lower is better)

| Structure | Year | Cell Types | Approximate Literature Area | Notes |
| :--- | :---: | :---: | :---: | :--- |
| Cube | — | 1 | `6.000` | Trivial cubic tiling |
| Rhombic dodecahedron | — | 1 | `~5.345` | FCC Voronoi cell |
| Kelvin structure (truncated octahedron, curved) | 1887 | 1 | `~5.306` | Held for >100 years (flat BCC Voronoi is slightly higher; minimal-surface Kelvin relaxes curved hexagonal faces) |
| Weaire–Phelan structure | 1994 | 2 | `~5.290` (1994 rounded) / `~5.288` (2017 higher-precision literature) | Disproved Kelvin's conjecture (~0.3% lower); best known candidate, **global optimality remains open** (confirmed open in 2025 LMS literature) |

> **Baseline Warning:** Never declare a new record by comparing against a rounded `5.290` figure. In Cycle 1, independently reproduce both Kelvin and Weaire–Phelan at high precision (including mesh-refinement extrapolation and exact error bounds) and lock the verified baseline interval.

## 2. Primary & Intermediate Objectives

- **Ultimate Objective (Level 6):** Rigorous solution to the Kelvin problem.
- **Primary Intermediate Objective (Levels 3–4):** Discover and rigorously verify a space-filling equal-volume 3D partition with strictly smaller surface area per unit volume than the Weaire–Phelan foam, establishing exact geometric admissibility, equal volumes, periodic/tiling compatibility, numerical precision, and literature novelty.

## 3. Core Simulation & Verification Stack

- **Surface Evolver (Ken Brakke):** Open-source minimal-surface optimization engine used in the original 1994 Weaire–Phelan discovery.
  - Reference upstream `.fe` files published by Ken Brakke:
    - `twointor.fe` — Kelvin structure reproduction
    - `phelanc.fe` — Weaire–Phelan structure reproduction
  - Target host environment: Apple Silicon macOS (check source build / Homebrew / MacPorts compatibility and verify numerical reproducibility directly in Cycle 1).
- **3D Discovery Engine:** Python + Surface Evolver + geometry/topology generators + evolutionary/combinatorial/analytical tools developed incrementally as dictated by unanchored abduction.
- **Rigorous Verification Stack:** Independent Python/C++ re-implementation, exact volume & zero-overlap validation, periodic boundary checking, mesh-convergence analysis, interval arithmetic, and Lean 4 formalization where applicable.

### Critical Failure Modes (Primary Targets for Opus Adversarial Audits)
False records in foam area minimization routinely arise from:
- Cell volume drift or non-exact volume normalization
- Face double-counting or inconsistent shared-face vs interfacial-area normalization
- Subtle spatial overlaps, gaps, or topological pinches
- Periodic boundary / fundamental-domain incompatibility
- Mesh discretization / coarse triangulation artifacts (comparing an unverified low-resolution mesh against a high-resolution reference)
- Non-novelty (rediscovering previously published Frank–Kasper, clathrate, or foam candidates)

Always compare a **rigorously verified upper bound** for a new candidate against a **rigorously verified lower bound / high-precision bracket** for Weaire–Phelan.

## 4. Non-Binding Exploratory Seeds (For Stage 2 Reference Only)

The project sponsor noted three illustrative exploration avenues as background context ONLY (strictly **NOT pre-committed**, and MUST NOT be seeded into Stage 1 unanchored abduction prompts with Carbon High):
- Crystalline / topologically close-packed phases (e.g., Frank–Kasper / tetrahedrally close-packed crystals; Weaire–Phelan arose from A15, while several other Frank–Kasper phases were previously tested without beating WP).
- AI-guided evolutionary / generative search over seed configurations and cellular topologies (e.g., equal-volume 3D Laguerre / power tessellations coupled to Surface Evolver).
- Aperiodic / quasicrystalline structures (studied e.g. in 2017 work approaching but not beating Weaire–Phelan).

Research direction remains fully autonomous: follow the Two-Stage Unanchored Abduction protocol (`AGENTS.md`) and let primary-source literature + unanchored abduction + independent Opus verification govern strategy.

## 5. Mandatory Deliverable — Interactive 3D Viewer & Live Record Dashboard

Build and maintain a clean interactive 3D viewer and live record dashboard under `dashboard/` so the user can intuitively observe research progress and inspect discovered 3D structures directly:
- **Live Record Summary Cards:**
  - Verified reference baseline area (Weaire–Phelan reproduced high-precision figure, e.g. `≈ 5.288...`, plus Kelvin baseline)
  - Current best verified candidate record
  - Total structures explored / benchmarked
  - Total independently verified structures (Opus audited)
- **Interactive 3D Inspector:**
  - Orbit / zoom / rotate 3D meshes of Kelvin, Weaire–Phelan, and every notable discovered candidate
  - Side-by-side comparison mode against Weaire–Phelan / Kelvin
  - Individual cell isolation & geometry inspection (face count distribution, cell volumes, per-cell surface areas, curvature/plateau borders)
  - 3D-printable export support (e.g., STL/OBJ/GLTF) for verified milestone structures

Prioritize substantive mathematical and computational discoveries over unnecessary UI bloat — build a crisp, functional, data-driven viewer fed directly from verified `structures/` and `experiments/results/` artifacts.

## 6. Success Ladder

| Level | Description |
| :--- | :--- |
| **Level 1** | Reproduce Kelvin and Weaire–Phelan reference baselines at high precision |
| **Level 2** | Discover a genuinely novel equal-volume space-filling 3D partition not in prior literature |
| **Level 3** | Discover a structure with lower area than Weaire–Phelan + independent numerical verification |
| **Level 4** | Rigorously prove exact geometric admissibility and strict record improvement over Weaire–Phelan |
| **Level 5** | Prove global optimality within a broad structural family |
| **Level 6** | Prove global optimality over all equal-volume partitions of $\mathbb{R}^3$ (complete solution to the Kelvin problem) |
