# Spec S8 — Pure `{Z12, Z13_iso_0, Z14}` Lean 4 Theorems, `{Z12, Z14}` Audit & Joint SAT

**Status:** SEALED PRE-REGISTRATION (Cycle 3A & 3B — prior to execution)  
**Branch:** `research/cycle3`  
**Origin:** Converged in Debates `D3` and `D4` (`docs/debates/D4_decision_summary.md`), hardened with `S8-L1` through `S8-L4`.  
**Independent Auditor:** Persistent Claude Code Opus (`xhigh`, `V4A` for `S8-A`, `V4B` for `S8-B`).

---

## 1. Split Structure (`Cycle 3A` Guaranteed Core vs. `Cycle 3B` Discovery/Obstruction SAT)

### Part A (`S8-A`, Cycle 3A — Zero-Discovery-Risk `sorry`-Free Lean 4 Theorems & Primary Literature Audit)
1. **Primary Literature Audit (`S8-L4`):** Audit Dutour Sikirić, Delgado-Friedrichs & Deza (2010, *Acta Cryst. A* 66:602–615) and related space-fullerene literature to determine whether `A15` uniqueness on `{Z12(0,12,0), Z14(0,12,2)}` is proved locally (independent of $N$ and symmetry) or only within bounded fundamental-domain catalogs.
2. **`sorry`-Free Lean 4 Module (`lean/KelvinFoam/Z13Halo.lean`, standard axioms only):**
   - **Theorem 1 (`S8-L2`, zero external trust in `plantri`):** Prove **inside Lean 4 (`decide`)** via finite dual-triangulation shell expansion around the unique degree-4 vertex $q$ that there exists **a unique** 3-connected cubic planar map with face vector `(f4=1, f5=10, f6=2)` (`Z13_iso_0`, quad ring `[5,6,5,6]`, hexagons at dual distance 2, never adjacent).
   - **Theorem 2 (Unconditional Pure-Alphabet Halo on Cell-Simple Covers):** On any cell-simple finite periodic cover (e.g., lifting $\mathbb{T}^3$ to $2\mathbb{Z}^3$ to eliminate self-adjacencies while preserving cell fractions) composed solely of `{Z12(0,12,0), Z13_iso_0, Z14(0,12,2)}`:
     - Every `Z13_iso_0` pairs its unique quad with another `Z13_iso_0` (`D = n_{13}/2` dimers).
     - `0°`-aligned dimers are impossible (would force adjacent hexagons on an equatorial cell, absent from the alphabet).
     - In every `90°`-twisted dimer, all 4 equatorial neighbors contain a hexagon and therefore **cannot be `Z12(0,12,0)`**.
   - **Theorem 3 (`S8-L1`, Double-Counting-Free Exact Half-Face Conservation & 3D Dimer Bound):**
     - Partitioning hexagonal foam faces into $E_{14,14}^{\text{hex}} \sqcup E_{13,14}^{\text{hex}} \sqcup E_{13,13}^{\text{hex}}$ proves the exact identity
       $$n_{14} + e_{13,13}^{\text{hex}} = n_{13} + e_{14,14}^{\text{hex}},$$
       reducing cleanly to **$n_{14} \ge n_{13}$** whenever $e_{13,13}^{\text{hex}} = 0$ (strict rings, explicitly NOT claimed unconditionally when extended-ring dimer-dimer hexagon contacts exist!).
     - **3D Dimer Pentagon Cap:** On every `Z13_iso_0` cell in a `90°` dimer, the 2 pentagons bordering the shared quad meet non-`Z12` equatorial cells, proving **at most 8 of `Z13_iso_0`'s 10 pentagons can touch `Z12` cells**.

### Part B (`S8-B`, Cycle 3B — Separate Local-Ball & Finite-Torus Joint SAT)
Explicitly maintain **TWO logically distinct SAT encodings and claim templates**:
1. **Local-Ball Shell-2/3 SAT in $\mathbb{R}^3$ (NO periodic wrap-around):**
   - Jointly enforce adjacency across `A-cap + B-cap + X-belt` around a `90°` `Z13_iso_0 === Z13_iso_0` dimer using `{Z12(0,12,0), Z13_iso_0, Z14(0,12,2)}` (testing both strict-ring $e_{13,13}^{\text{hex}} = 0$ and general extended rings allowing $n_{14} = 0$).
   - **Valid Scope of UNSAT:** Proves a **universal No-Go theorem** for ALL cell-simple 3D foams (arbitrary periodic $N$ AND aperiodic in $\mathbb{R}^3$).
2. **Periodic-Torus SAT ($N \le 28$, `S8-L3` guarded):**
   - Enforce (i) exact face-to-face pairing, (ii) every foam vertex link isomorphic to $K_4$ (true 3-manifold), and (iii) a $\mathbb{Z}^3$ translation cocycle $\mathbf{s}_e \in \mathbb{Z}^3$ summing to $\mathbf{0}$ on every dual triangle whose image spans a rank-3 lattice (excluding $S^2 \times S^1$).
   - **Valid Scope of UNSAT:** Proves non-existence **STRICTLY for periodic foams with $N \le 28$ cells** — NEVER generalized to arbitrary $N > 28$!
   - If SAT returns a periodic witness, construct its 3D embedding and relax in Surface Evolver `M 1 r3` + `t 1e-4; o;` unzip check.

---

## 2. Pre-Registered Pass / Kill Gates

- **`G8-A` PASS (`Cycle 3A`):** `lake build` succeeds with **0 `sorry`**, `#print axioms` reports only standard Lean 4 axioms (`propext`, `Classical.choice`, `Quot.sound`), and Opus `V4A` audits all theorem statements and proofs.
- **`G8-B` Gates (`Cycle 3B`):**
  - **Universal No-Go PASS `[P]`** if Local-Ball Shell-2/3 SAT is UNSAT (with independent DRAT/verification check by Opus `V4B`).
  - **Bounded Periodic No-Go PASS `[V]`** if Local-Ball is SAT but Periodic-Torus SAT is UNSAT for all $N \le 28$.
  - **Level 3 PASS** if a periodic witness relaxes in SE to verified PL UB `< 5.28833898`; **KILL constructive branch** if all witnesses unzip or stay `>= 5.2900`.
