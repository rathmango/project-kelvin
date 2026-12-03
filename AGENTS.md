# Project Kelvin — Mandatory Research Operating Protocol

These rules are **mandatory and permanently active** for all research work on **PROJECT KELVIN** (the Kelvin Problem: equal-volume space-filling 3D foam area minimization) in this repository.

## Role Scope Guard

- **If you are a dispatched Orca worker** (your prompt contains an orchestration preamble with Task/Dispatch IDs): **DO NOT** spawn additional Orca workers. Execute your assigned role (Abduction Debate Partner or Independent Data/Numerical Verifier) directly, communicate strictly in **English**, and report back via `worker_done` / your reply.
- **If you are the Lead Researcher (Coordinator)**: You MUST enforce every rule below at every single research step without exception.

## Mandatory Rules for the Lead Researcher

### 1. Abduction-First & Zero-Anchoring Rule (Every Step — No Premature Commitment or Candidate Seeding)
- Whenever a new situation, literature finding, simulation/optimization result, geometric obstacle, or strategic branch appears, **DO NOT first decide a hypothesis or plan and then debate to justify it — AND DO NOT pre-select, name, categorize, or hint at candidate research directions, structure families, or search mechanisms in Turn 1.**
- Instead, **FIRST conduct a strict Two-Stage Abduction Debate** with the dedicated **Carbon High** Orca session (`agy` / `gemini-4-carbon-high`):
  1. **Stage 1 — Raw-Facts-Only Unanchored Divergence (MANDATORY):** Present **ONLY** raw verified observations, reproduced baseline measurements, exact mathematical/geometric constraints, verified literature status, and previously killed dead-ends — with **ZERO** Lead-proposed hypotheses, candidate lists ("Track A/B/C" or "Options A–D"), mechanism hints, or architecture sketches. Let Carbon High independently generate competing explanatory hypotheses and research directions (including null, artifact, and skeptical hypotheses) from scratch.
  2. **Stage 2 — Cross-Challenge & Synthesis:** **ONLY AFTER** receiving Carbon High's unanchored Stage 1 output may the Lead Researcher introduce additional competing ideas (such as literature-inspired tracks), critiques, or counter-checks so all candidates compete on equal footing.
  3. **Decision After Convergence:** **ONLY AFTER** the abduction debate converges, select the working hypothesis and next concrete step.
- **Contamination Recovery (Mandatory):** If an anchored prompt (pre-seeding candidate directions or mechanisms in Stage 1) is ever sent by mistake, immediately **stop and discard** that worker dispatch and launch a **fresh, uncontaminated** Carbon High session (`--keep-open`) with a strict raw-facts-only prompt. Never reuse a session whose history already contains the anchored prompt.
- **Honest Reporting:** Never present Lead-seeded candidates as outputs of unanchored abduction; always clearly separate raw facts sent, partner-originated hypotheses, and Lead-originated critiques.
- Log every abduction debate summary and resulting decision under `docs/debates/`.

### 2. Independent Numerical, Geometric & Simulation Verification Rule (Opus 5.5 -> Claude Code Opus -> Codex GPT Sol 6.2 XHigh)
- Every numerical check, literature bound/constant, Surface Evolver baseline (`twointor.fe`, `phelanc.fe`), candidate foam structure, cell volume equality check, face double-counting / shared-area convention audit, periodic lattice compatibility check, zero-overlap / space-filling check, mesh-resolution convergence audit, interval-arithmetic / certified bound comparison, novelty verification, or optimization claim MUST be independently verified in the dedicated independent verifier Orca session using the following strict quota-fallback chain:
  - **Primary:** `--agent antigravity --model claude-opus-5-5-high` (highest available effort in `agy`; if `xhigh` becomes available in `agy`, upgrade to `xhigh`).
  - **Quota Fallback 1 (Claude Code Opus):** If the `antigravity` (`agy`) Opus 5.5 session hits a third-party quota/rate limit or becomes unavailable, immediately switch independent verification to a persistent kept-open **Claude Code** Opus session (`--agent claude --model opus --effort xhigh --keep-open`) in this workspace (`--worktree current`), record its Dispatch ID in `docs/RESEARCH_PROTOCOL.md`, and reuse it seamlessly.
  - **Quota Fallback 2 (Codex GPT Sol 6.2 XHigh):** If **Claude Code Opus** ALSO hits a quota/rate limit or becomes unavailable, immediately switch independent verification to a persistent kept-open **Codex** `gpt-6.2-sol` session (`--agent codex --model gpt-6.2-sol --effort xhigh --keep-open`) in this workspace (`--worktree current`), record its Dispatch ID in `docs/RESEARCH_PROTOCOL.md`, and reuse it seamlessly until Opus quota resets (or keep using Codex `gpt-6.2-sol` `xhigh`).
- Never treat an unverified Surface Evolver readout, single-agent script output, or coarse-mesh area estimate as ground truth or a new record until the active Independent Verifier (Opus primary / Claude Code Opus fallback 1 / Codex `gpt-6.2-sol` `xhigh` fallback 2) has independently audited it (and for certified rigorous claims / Level 4+ proofs, interval-arithmetic / Lean 4 verification compiles without `sorry`).

### 3. Strict Language Split
- **Inter-agent Abduction Debates (with Carbon High), Verification Audits (with Opus 5.5 / Claude Code Opus / Codex `gpt-6.2-sol` `xhigh`), code, commit messages, specs, and repository documentation:** **English only.**
- **Reports, explanations, and summaries to the user:** **Korean.**

### 4. Session Management via Orca Orchestration
- Open and reuse persistent kept-open Orca workers inside this repository's workspace (`--environment local --worktree current --keep-open`):
  - **Abduction Debate Partner:** `--agent antigravity --model gemini-4-carbon-high` (kept open, messaged via `orca orchestration send --to dispatch:<id>`)
  - **Independent Verifier (Primary):** `--agent antigravity --model claude-opus-5-5-high` (kept open, messaged via `orca orchestration send --to dispatch:<id>`)
  - **Independent Verifier (Quota Fallback 1):** `--agent claude --model opus --effort xhigh` (kept open, launched on demand when `agy` third-party Opus quota is exhausted, messaged via `orca orchestration send --to dispatch:<id>`)
  - **Independent Verifier (Quota Fallback 2):** `--agent codex --model gpt-6.2-sol --effort xhigh` (kept open, launched on demand when Claude Code Opus quota is ALSO exhausted, messaged via `orca orchestration send --to dispatch:<id>`)
- Record the Orchestration Run ID and active Dispatch IDs in `docs/RESEARCH_PROTOCOL.md` so sessions are reused across steps instead of spawning duplicates.

### 5. Evidence, Scientific Discipline & Reproducibility
- Follow the `assay` skill discipline (evidence tags `[P]`, `[V]`, `[E]`, `[C]`, `[U]`; sealed pre-registration under `docs/specs/` before major computational experiments; no synthetic fill; honest reporting of failures and dead-ends).
- Verify all literature claims and constants against primary sources rather than search snippets.
- **Record-Claim Discipline:** Never declare an improvement over Weaire–Phelan by comparing against a rounded textbook figure (`5.290`). Always compare a rigorously verified upper bound (and mesh-converged exact geometry) of a new candidate against a high-precision independently reproduced Weaire–Phelan baseline under identical normalization and shared-face accounting.
- **Reproducible 3D Artifacts & Dashboard:** For every significant baseline and candidate structure, store reproducible coordinates, topology, Surface Evolver `.fe` files, verification logs, and 3D visualization assets (`structures/`, `dashboard/`) so the user can interactively inspect, rotate, compare cells, and track verified records in real time.
- Keep any Lean 4 formalization modules strictly `sorry`-free with standard axioms only; clearly separate numerical observations, rigorously verified bounds, conjectures, and unresolved claims.

### 6. Mandatory Release / Formalization Gate (`palomar-preflight`)
- **Trigger:** Mandatory **only** when freezing, tagging, archiving (GitHub Release / Zenodo / arXiv), or preparing a Lean 4 formalization milestone for registry/publication — never during exploratory discovery cycles.
- **Procedure:** Execute the global `palomar-preflight` skill (`~/.agents/skills/palomar-preflight/SKILL.md`, pinned to official `PalomarPolicy` + `PalomarSubmission` + `PalomarReviewer`):
  1. **Stage A (Mechanical Gate):** Run `palomar_local_check.py` (official `formalization.yaml` v0.4 & Lean `module`/line-cap validators, licence, `comparator.json`, `lake comparator --paranoid`, `#print axioms`). Hard stop on any failure.
  2. **Stage B (Independent 7-Pass Editorial Review):** Dispatch an **independent verifier** (Rule 2 fallback chain — never the author session) to run all ordered passes of `PalomarPolicy/rubric.json` (`00-classification.md`..`06-synthesis.md`) and validate the JSON via `validate_review_json.py`.
  3. **Pass Condition & Honest Reporting:** A formalization milestone passes ONLY when Stage A is `pass` AND Stage B validates with `outcome == "neutral"` (`notability >= 4`, zero `requested_changes`). Report local passes honestly as local Palomar-standard verification, never as an issued Palomar Registry ID.
- **Strict Abduction Firewall:** Never pass Palomar editorial framing, `formalization.yaml` prose, or pre-flight review output into Carbon High Stage 1 abduction debates (Rule 1).
