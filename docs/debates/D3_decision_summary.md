# Debate D3 — Decision Summary & Converged Cycle 3 Roadmap

**Date (UTC):** 2026-12-02  
**Participants:** Lead Researcher (`gemini-4-neon-xhigh`) & Persistent Abduction Partner (`gemini-4-carbon-high`, follow-up dispatches `ctx_11b7810fad09` [Stage 1] and `ctx_f09bac7bb4a4` [Stage 2], Run `run_4a2574d28cf5`)  
**Protocol Compliance:** Strict Two-Stage Zero-Anchoring Abduction (`AGENTS.md` Rule 1).

---

## 1. Transparent Attribution Separation (Zero-Anchoring Audit Trail)

1. **Raw Facts Sent in Stage 1 (`docs/debates/D3_stage1_raw_facts.md`):**
   - Strictly verified Cycle 1 + Cycle 2 baselines, Opus `V1`/`V2`/`V3` locked numbers (`WP = 5.28833899`, `Kelvin = 5.30627602`, `N12_f13_0 = 5.3032764` stored / `≈ 5.303250 [E]` relaxed, `s6_P42a_curvedopt = 5.3033682`, `s^k t` positive defect slope `+0.0537 -> +0.0539`), `S5`/`S6`/`S7` verdicts & kills, and `V3` audit findings (`R1–R12`). **Zero** Lead hypotheses, tracks, or mechanism hints were sent in Stage 1.
   - *(Minor factual precision update noted transparently in Stage 2: exact `V2` JSON figures for `C14/C15/Z/H/sigma/s2t/s3t/s4t` were synchronized verbatim into `D3_stage1_raw_facts.md`.)*
2. **Partner-Originated Hypotheses & Insights (`docs/debates/D3_stage1_carbon_raw.md`):**
   - Identified the **three-tier foam landscape** (`WP` isolated at `5.28834`; TCP band `5.291–5.302`; non-TCP floor `5.30325–5.30337`).
   - Discovered the **`Z12`-exclusion halo arithmetic**: `G5.1`'s unique strict 1-shell (`2×Z13_iso_0 + 4×Z14(0,12,2)`, zero `Z12`) has core mean face count $82/6 = \mathbf{13.6667}$ — matching `N12_f13_0` — explaining `Z12` starvation across non-TCP foams (`E2`).
   - Identified the **`5.256` single-cell lower-bound ceiling** (`E6`): because `Z12` in `A15` achieves `S_12 = 5.256158`, no purely single-cell local inequality can ever prove a lower bound above `5.256` without global discharging constraints.
   - Formulated competing explanations `E1` (straight disclination-rod optimality of `A15`), `E3` (dilute-quad unzipping vs. percolating quad jamming), `E4` (`S7` Laguerre tautology + indefinite-Hessian screening error + high-symmetry $N=16\dots 64$ blind spot), and `E5` (`{Z12, Z14}` rod-weaving uniqueness & high-$N$ 3D TCPs like Kim's `N56`).
   - Proposed five candidate directions (`D3-R1..R5`), including joint Shell-2/3 SAT + Lean 4 theorems, non-Laguerre MBO, high-symmetry $N=16\dots 64$ crystal search, exact rational/interval `[P]` upper-bound certificates, and discharging lower bounds.
3. **Lead-Originated Stage 2 Critiques & Competing Proposals (`docs/debates/D3_stage2_carbon_reply.md`):**
   - Proved that in the pure alphabet `{Z12(0,12,0), Z13_iso_0, Z14(0,12,2)}`, **both** forced `Z13_iso_0 === Z13_iso_0` dimerization and absence of adjacent hexagons on every cell are **unconditional** (Carbon High refined the Lean 4 statement via the $2\mathbb{Z}^3$ cell-simple cover lift and derived the immediate strict-ring discharging bound $n_{14} \ge n_{13}$).
   - Challenged grid-based multi-phase MBO (`D3-R2`) on 3D marching-tetrahedra fragility and proposed **Non-Laguerre Periodic Simplicial Dual Flip-Annealing** (`Pachner 2-3/3-2/4-4` directly on periodic 3D triangulations $\mathcal{T}$ of $\mathbb{T}^3$, filtered by `S7`'s Aurenhammer LP infeasibility). Carbon High conceded on dropping grid MBO and sharpened Simplicial Flip-Annealing with three mandatory guards: log-barrier positive simplex orientation ($\det(\tau) > \delta > 0$), 27-image `r0.5` embeddedness check, and PSD-guarded `r0.5` KKT scoring + SE `t; o;` unzip verification.
   - Insisted on checking primary literature (Dutour Sikirić–Delgado-Friedrichs–Deza 2010) on `{Z12, Z14(0,12,2)}` uniqueness *before* SAT compute, and scoping exact rational/interval `[P]` PL upper-bound certification in lightweight Python (`fractions` + `mpmath.iv`) rather than heavy Lean 4 arithmetic.

---

## 2. Explicit Kills / Deferrals From Debate D3

- **KILLED — Grid-Based Multi-Phase MBO / Allen–Cahn (`D3-R2` original):** Replaced by lower-risk, exact-manifold **Log-Barrier Guarded Non-Laguerre Simplicial Dual Flip-Annealing** (`Spec S9`).
- **KILLED — Standalone Single-Cell Lower Bounds (`D3-R5`):** Blocked by the `5.256` `Z12` ceiling (`E6`); global topological discharging is merged directly into `Spec S8`.
- **KILLED — Heavy Lean 4 Floating/Interval Geometry (`D3-R4` Lean arithmetic branch):** Exact rational/interval `[P]` PL upper-bound certification is scoped cleanly in Python (`fractions` + `mpmath.iv`, `Spec S10`), reserving Lean 4 strictly for `sorry`-free discrete combinatorics & discharging (`Spec S8`).

---

## 3. Converged Cycle 3 Execution Plan (3 Sealed Pre-Registered Specs)

All three Cycle 3 specs will be sealed under `docs/specs/` prior to execution and independently audited by persistent Claude Code Opus (`xhigh`) in `V4`:

### Spec `S8` — Exact `{Z12, Z13_iso_0, Z14}` Joint SAT, `{Z12, Z14}` Uniqueness Audit & `sorry`-Free Lean 4 Theorems
- **Targets:** `E1`, `E2`, `E5`, `E6` (Level 2/4 `[P]` mathematical results).
- **Deliverables:**
  1. Primary-source audit of Dutour Sikirić, Delgado-Friedrichs & Deza (2010) & combinatorial check on whether `A15` is the unique periodic `{Z12(0,12,0), Z14(0,12,2)}` space-fullerene.
  2. Complete **joint Shell-2/Shell-3 + periodic-torus ($N \le 28$) SAT / exact-cover search** for pure `{Z12(0,12,0), Z13_iso_0, Z14(0,12,2)}` foams (closing `V3 R9` definitively; relaxing any witness directly in SE `M 1` `r3`).
  3. **`sorry`-free Lean 4 formalization** (standard axioms only) proving on cell-simple periodic covers: uniqueness of `Z13_iso_0` (`G5.0`), unconditional `0°`-dimer impossibility, unconditional `90°`-dimer `Z12` equatorial exclusion, and the strict-ring discharging bound $n_{14} \ge n_{13}$ (plus extended-ring $\langle F \rangle$ bound).
- **Kill / Pass Gates:** UNSAT on joint Shell-2/3 or periodic SAT yields a rigorous **`[P]` No-Go Theorem** permanently killing constructive pure `{Z12, Z13_iso_0, Z14}` discovery; if SAT, Level 3 PASS if SE `< 5.28833898`, KILL if all witnesses unzip or stay `>= 5.2900`.

### Spec `S9` — Non-Laguerre Simplicial Flip-Annealing + PSD-Guarded High-Symmetry Search ($N = 16\dots 64$)
- **Targets:** `E4(1–3)` and `E5` vs. `E1`/`E3`; permanently closes `V3 R7`, `R8`, `R10`.
- **Deliverables:**
  1. **True Non-Laguerre Negative Control & Discovery (`closing V3 R10`):** Construct an explicit $\det(\tau) > 0$ non-regular periodic triangulation (e.g., periodic Schönhardt-twisted complex) certifying `S7` Aurenhammer LP infeasibility ($\varepsilon_{\max} < -10^{-4}$); run **Simplicial Dual Pachner Flip-Annealing** ($N \in \{8\dots 16\}$, guarded by log-barrier $\det(\tau) > \delta$, 27-image `r0.5` embeddedness, PSD-projected `r0.5` KKT energy, and `S7` non-Laguerre filter) into SE (`M 1` + `t 1e-4; o;` unzip verification).
  2. **Auditable $N=12\dots 16$ Rerun & High-Symmetry $N=16\dots 64$ Wyckoff Sweep (`closing V3 R7, R8`):** Run the PSD-guarded `r0.5` surrogate + dual `S_Lag <= 5.330` handoff with full disk-persisted raw basin JSON on $N=12\dots 16$; sweep 2–5 orbit cubic, tetragonal, hexagonal, and rhombohedral space groups across $N \in \{16\dots 64\}$; independently audit Kim's `N56 = 5.294032`.
- **Kill / Pass Gates:** Level 3 PASS if verified `M 1` PL UB `< 5.28833898`; Level 2 Non-TCP Record PASS if verified novel non-TCP `< 5.30320`; KILL if $\ge 40$ SE-relaxed non-Laguerre duals unzip or stay `>= 5.30325` AND $\ge 120$ high-symmetry $N=16\dots 64$ Wyckoff families yield zero non-TCP `< 5.3020` and zero standalone non-`s^k t` TCP `< 5.2935`.

### Spec `S10` — Stress-Free `N12_f13_0` Lock, Exact Rational/Interval `[P]` PL Upper-Bound Certifier & 3D Benchmark Sync
- **Targets:** `E6` + permanent Level 4 verification infrastructure + complete closure of `V3 R1, R5, R12`.
- **Deliverables:**
  1. Relax `s3_uncon_N12_f13_0_curvedopt` at its 5D Newton-optimized stress-free lattice to converged `p4/r3` (locking `≈ 5.303250 ± 5e-7` from `[E]` to `[V]`, preserving `r2`/`r3` dumps locally).
  2. Build a standalone Python (`fractions.Fraction` + `mpmath.iv`) **exact rational equal-volume ($V_i \equiv 1 \in \mathbb{Q}$) + exact rational 27-image embeddedness + rigorous interval-arithmetic PL area `[P]` certifier**, and run it on `A15` (`WP`), `Kelvin`, stress-free `N12_f13_0`, and `s6_P42a_curvedopt`.
  3. Synchronize verified coordinates, `.fe` files, STL exports, and live dashboard assets under `structures/` and `dashboard/`.
- **Kill / Pass Gates:** Independent Opus `L3` verification (`V4`) confirms exact rational $V_i \equiv 1$, zero rational self-intersections, and certified `[P]` interval upper bounds across all four benchmark foams.
