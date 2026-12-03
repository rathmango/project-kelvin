# Project Kelvin — Research Operating Protocol & Active Orca Sessions

This document is the operational runbook for [AGENTS.md](../AGENTS.md).

## 1. Per-Step Workflow Loop (Strict Order)

1. **Observe / Gather Raw Evidence:** Collect primary-source literature, Surface Evolver reproductions (`twointor.fe`, `phelanc.fe`), geometric invariants, or candidate space-filling structures without prematurely locking in a conclusion.
2. **Independent Numerical & Geometric Audit (Opus — English):** Send raw Surface Evolver outputs, mesh geometries, cell volumes, face-area accounting (shared-face convention), periodic boundary checks, convergence curves, or literature constants to the persistent Opus Orca worker for independent adversarial double-checking.
3. **Two-Stage Zero-Anchoring Abduction Debate (Carbon High — English):**
   - **Stage 1 (Raw-Facts-Only):** Send ONLY raw verified observations, reproduced baseline measurements, exact mathematical constraints, and killed dead-ends to Carbon High — **NEVER** list candidate directions ("Track A/B/C", "Options A–D") or inject Lead Researcher hypotheses in Turn 1. Let Carbon High independently generate competing explanatory hypotheses and discovery directions (including null/artifact/skeptical hypotheses).
   - **Stage 2 (Cross-Challenge):** Only AFTER receiving Carbon High's unanchored Stage 1 response may the Lead Researcher introduce additional competing ideas, critiques, or counter-checks so all candidates compete on equal footing BEFORE deciding.
   - If an anchored prompt is ever sent accidentally, stop/discard that dispatch immediately and launch a fresh uncontaminated Carbon High session.
4. **Seal Spec & Execute:** Record every debate summary and decision in `docs/debates/`. For computational discovery or verification runs, seal a pre-registered spec in `docs/specs/` before executing scripts in `experiments/scripts/` and storing raw outputs in `experiments/results/` and `structures/`. Update the interactive 3D viewer and live record dashboard (`dashboard/`) whenever verified milestones or notable candidates arrive.
5. **Report to User (Korean):** Present verified facts, debate summary, Opus verification verdict, 3D dashboard updates, and decided next action in Korean.

## 2. Active Persistent Orca Sessions

- **Orca Project / Worktree:** `c2b10acb-5d11-48f8-a637-a3b9c4d6921f::/Users/mingyu/project-kelvin` (`repo:c2b10acb-5d11-48f8-a637-a3b9c4d6921f`)
- **Repository Path:** `/Users/mingyu/project-kelvin`
- **Active Research Branch:** `research/cycle5` (branched from `research/cycle4` commit `a695925`; frozen public milestone on `main` commit `9b04380`)
- **Orchestration Run ID:** `run_4a2574d28cf5`

| Role | Agent | Model | Effort | Language | Dispatch ID | Status |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| Abduction Debate Partner | `antigravity` (`agy`) | `gemini-4-carbon-high` | `high` | English | `ctx_ed7c23ab9489` (follow-up of `ctx_3db124befcf6`, terminal `structworker_29f17bb3-a918-49b6-8dc1-cd73b208eebd`; prior D1–D6 `ctx_1223177f6bc9`, `ctx_2551365944e6`, `ctx_58b41c4484cc`, `ctx_d894e8932458`) | active (kept open, Debate D7 Stage 1 & 2 converged) |
| Independent Verifier (Primary) | `antigravity` (`agy`) | `claude-opus-5-5-high` | `high` | English | `ctx_6c473d394ecc` | stopped (3rd-party quota exhausted at Cycle 1 init) |
| Independent Verifier (Quota Fallback 1) | `claude` (Claude Code) | `opus` | `xhigh` | English | `ctx_a009fc2ea813` (follow-ups `ctx_8b56734a7e0a`, `ctx_8fcd271b7756`; prior `ctx_6f3e054ab1a2`, `ctx_c61e8bcb247e`, `ctx_878fc1194a3c`) | stopped (weekly quota exhausted at V4B; Audits V1–V4A complete) |
| Independent Verifier (Quota Fallback 2) | `codex` (Codex CLI) | `gpt-6.2-sol` | `xhigh` | English | `ctx_1630a0e6b157` (follow-up of `ctx_8037fd016da5`, `ctx_260d0afcc4a7`, `ctx_9564dbbb366f`, `ctx_7b65f1fbf70c`; terminal `structworker_60778d88-d95a-45ba-bcf3-81022013a85e`) | active (kept open, Audits V4B, V5A/V5B, & V6A/V6B complete) |

## 3. Repository Map

- `AGENTS.md` — Mandatory research operating rules (identical protocol to Projects 103 & 1066)
- `docs/PROJECT_BRIEF.md` — Complete Project Kelvin scientific problem statement, targets, tools, success levels, and 3D dashboard specification
- `docs/debates/` — Logged Two-Stage Abduction debates and convergence decisions
- `docs/verifications/` — Independent Opus adversarial verification audits (baseline checks, candidate falsification, convergence & volume audits)
- `docs/specs/` — Sealed pre-registered experimental & verification specifications
- `experiments/scripts/` — Reproducible simulation, tessellation, search, and verification scripts
- `experiments/results/` — Raw structured JSON/CSV outputs of executed experiments
- `structures/` — Reproducible 3D foam files (`.fe`, coordinates, topology, periodic lattice vectors, printable/viewable 3D exports)
- `dashboard/` — Interactive 3D structure viewer & live record comparison dashboard

## 4. Success Ladder Tracker

| Level | Milestone | Status |
| :--- | :--- | :--- |
| **Level 1** | Independent high-precision reproduction of Kelvin (`twointor.fe`) and Weaire–Phelan (`phelanc.fe`) baselines in Surface Evolver + Opus audit | **PASS (Verified `V1_baselines_audit.md`: WP $5.28833899 \pm 10^{-8}$, Kelvin $5.30627602 \pm 10^{-8}$)** |
| **Level 2** | Discovery of a genuinely novel equal-volume space-filling structure absent from prior literature | **PASS (`[P]` + `[V]` Certified `V2`, `V3`, `V4A`):** `s10_N12_f13_0_stressfree` ($N=12$, primitive, $P\bar{1}$ within `3e-5`, `1×Z12 + 2×Z13_iso_0 + 4×Z14(0,12,2) + 5×Z14(2,8,4)`) achieves an **independently re-proved pure-rational `[P]` PL upper bound `5.303315769628412`** (`1325828942407103/250000000000000`, exact unit volumes, gap-free/overlap-free $w\equiv 1$ a.e., `0` improper intersections over certified $\mathbb{Z}^3$ shifts) and locked `[V]` continuum **`5.3032499 ± 1e-7`** (strain gain `9.0e-9`, `r3` Ritz stable `+3.724e-3`) — strictly below our `C2/c` reconstruction of Gabbrielli (2009) `P42a` (`5.3033682 ± 5e-7`, `[P]` PL UB `5.303441032970862`) by **`-1.183e-4 ± 6e-7`**. Lowest-area known stable periodic equal-volume non-TCP foam to our knowledge (2026-12-02). |
| **Level 3** | Candidate achieving lower surface area per unit volume than verified Weaire–Phelan baseline + independent numerical verification | Not met through Cycle 5 (`V6A/V6B` audited `S14`, `S15`, `S16`: stress-free `S12` + `3×3×3` defects all exhibit $\Delta E \ge +0.6904 > 0$, blind-`sigma`-calibrated `178`-family `4–9` DOF Wyckoff sweep found `0` non-`sigma` TCP or sub-`5.3020` non-TCP structures; proceeding to Debate `D7`) |
| **Level 4** | Rigorous proof of geometric admissibility, equal volumes, periodic compatibility, and strict upper-bound superiority over verified Weaire–Phelan | **Infrastructure `[P]` READY (`V4A` `G10.2`/`G10.3` PASS):** Pure-rational `[P]` PL partition & upper-bound certifier independently re-proved from scratch on `WP r4` (`5.28834731315`), `Kelvin r5` (`5.30628597341`), `s10_N12_f13_0_stressfree r3` (`5.30331576963`), and `s6_P42a_curvedopt r3` (`5.30344103297`) — ready to certify any Level 3 candidate immediately; strict superiority over WP remains open. |
| **Level 5** | Proof of local/global optimality within a well-defined structural family | **LOCAL OPTIMALITY `[P]` ACHIEVED (Cycle 5, `V6A/V6B` Verified) + COMBINATORIAL RIGIDITY `[P]`:** (1) Self-contained exact `fractions.Fraction` $L D L^\top$ + interval-arithmetic proof (`S15_partA_a15_level5_cert.json`, `verify_s15_rational_ldl.py`) proves **strict isolated local optimality of Weaire–Phelan `A15`** in BOTH **`26-DOF` ($N=8$, $\lambda_{\min} \ge 0.351171566$)** and **`194-DOF` ($N=64$, $2\times 2\times 2$ supercell across all `8` Bloch sectors, softest $X$ mode $\lambda_{\min} \ge 0.017768659$ intensive / `0.142149272` 8-cell unit)** equal-volume Laguerre spaces with certified open power-gap neighborhood (`>= 0.4801579`). (2) Pure-kernel Lean 4 (`A15UniversalCover*.lean`, zero `sorry`/`native_decide`) proves unconditional `n14 = 3*n12` stoichiometry and combinatorial universal-cover rigidity of `a15Inf` under `IsolatedZ12` + `MeridionalHexWaist`. Global optimality over all periodic equal-volume Laguerre or curved foams remains open. |
| **Level 6** | Full resolution of the Kelvin Problem (global optimality across all equal-volume partitions of $\mathbb{R}^3$) | Not started |

## 5. Publication–Research Context Firewall (Mandatory Parallel-Work Isolation)

Whenever manuscript drafting runs in parallel with ongoing discovery cycles (beginning with Paper 1 from frozen Cycle 3A commit `5a68e12` running alongside Cycle 3B):

1. **Strict Agent & Workspace Separation:**
   - **Publication Stream (`paper/`):** Executed ONLY by dedicated, isolated subagents (`paper-author`, `paper-auditor`) with read-only access to the frozen Cycle 3A verified corpus (`CLAIM_LEDGER.md` `C001–C031`, `V4A_cycle3a_audit.md`, `S8_S9_S10_amendment_log.md`, `experiments/results/S10_*`, `S8A_*`, `S9A_*`, `lean/KelvinFoam/*.lean`, `papers_local/`) and write access **strictly confined to `paper/`**.
   - **Research Stream (`experiments/`, `lean/`, `structures/`, `docs/specs/`, `docs/debates/`, `docs/verifications/`):** Executes strictly from pre-registered specs sealed prior to manuscript drafting (`S8-B`, `S9-B` sealed at commit `087bcdc`), verified by persistent Opus (`ctx_8b56734a7e0a`) and debated with persistent Carbon High (`ctx_20f9acf4b4c2`).
2. **Zero Reverse Leakage into Abduction or Research Verification:**
   - **NEVER** pass any `paper/` text, narrative framing, theorem packaging, publication claims, referee anticipation, or editorial priority into Carbon High (`ctx_20f9acf4b4c2`), into any `docs/debates/` Stage 1 raw-facts file (`D5`, `D6`, ...), or into Opus research audits (`V4B`, ...).
   - Both persistent Orca research sessions (`Carbon High` and `Opus`) remain completely blind to `paper/` so future abductive reasoning and independent scientific falsification remain 100% unanchored.
   - Any accidental leakage of manuscript framing into an abduction prompt triggers mandatory Contamination Recovery (`AGENTS.md` Rule 1).
3. **Mandatory Release / Formalization Gate (`palomar-preflight`, `AGENTS.md` Rule 6):**
   - Before tagging, archiving, or publishing any frozen Lean 4 formalization milestone (even when the hosted Palomar server is paused or out of API credits), run the global `~/.agents/skills/palomar-preflight/SKILL.md` workflow (`Stage A` `palomar_local_check.py` -> `Stage B` independent 7-pass `PalomarPolicy` review -> `validate_review_json.py`), archiving reports under `docs/verifications/` and requiring `status == "pass"` + `outcome == "neutral"`. Keep Stage B strictly isolated from Carbon High abduction sessions.
