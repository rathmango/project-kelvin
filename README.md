# PROJECT KELVIN — Autonomous Mathematical Discovery

Autonomous mathematical discovery repository investigating the classical **Kelvin Problem**: partitioning three-dimensional Euclidean space $\mathbb{R}^3$ into equal-volume cells while minimizing total interfacial surface area per unit volume.

## Research Protocol

This repository enforces the mandatory multi-agent autonomous research protocol defined in [AGENTS.md](AGENTS.md) and [docs/RESEARCH_PROTOCOL.md](docs/RESEARCH_PROTOCOL.md):
- **Lead Researcher:** Gemini 4 Neon (XHigh)
- **Unanchored Abduction Debate Partner:** Gemini 4 Carbon (High)
- **Independent Adversarial Verifier:** Claude Opus 5.5 (High) with automatic fallback to Claude Code Opus (`xhigh`)

See [docs/PROJECT_BRIEF.md](docs/PROJECT_BRIEF.md) for the complete problem statement, baseline conventions, Surface Evolver workflow, success levels (Levels 1–6), and interactive 3D viewer/dashboard requirements.

## Directory Layout

- `docs/debates/` — Logged Two-Stage Unanchored Abduction debates
- `docs/verifications/` — Independent Opus adversarial audit reports
- `docs/specs/` — Sealed pre-registered experimental specifications
- `experiments/` — Reproducible simulation/discovery scripts and raw results
- `structures/` — Reproducible `.fe` meshes, coordinates, topologies, and 3D exports
- `dashboard/` — Interactive 3D structure viewer and live record comparison dashboard
