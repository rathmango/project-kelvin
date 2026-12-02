# Sealed Pre-Registration Specification — S1: High-Precision Kelvin & Weaire–Phelan Baseline Reproduction

- **Spec ID:** `S1`
- **Cycle:** Cycle 1 (Level 1 Oracle Certification, per `assay` I4 & I5.d)
- **Regime:** Empirical / High-Precision Numerical Variational Optimization + Exact Linear-Mesh Admissibility Upper Bound
- **Author:** Lead Researcher (Gemini 4 Neon XHigh)
- **Independent Auditor:** Claude Code Opus (`xhigh`, Dispatch `ctx_a009fc2ea813`, `L3` cross-family independence)
- **Date (UTC):** 2026-12-02

---

## 1. Scientific Question & Oracle Certification Goal

Certify our Surface Evolver 2.70a (Apple Silicon arm64) simulation and geometry-verification pipeline by independently reproducing the continuum minimal surface areas of:
1. **Kelvin foam** (`structures/baselines/twointor.fe`, $N=2$ cells, $V_{\text{torus}} = 1$, $V_0 = 0.5$)
2. **Weaire–Phelan foam** (`structures/baselines/phelanc.fe`, $N=8$ cells, $V_{\text{torus}} = 8$, $V_0 = 1.0$)

Establish:
- Exact linear-model (`M 1`) piecewise-linear admissible upper bounds across refinement levels $r \in \{0, 1, 2, 3, 4\}$ (plus $r = 5$ for Kelvin).
- High-order quadratic-model (`M 2`) convergence across refinement levels $r \in \{0, 1, 2, 3\}$ (plus $r = 4$ for Kelvin).
- Richardson extrapolation limits as mesh edge length $h \to 0$ (linear $O(h^2) = O(F^{-1})$, quadratic $O(h^4) = O(F^{-2})$).
- Full independent geometric admissibility audit (volume equality, shared-face normalization, periodic wrap consistency, Euler characteristic per cell, Plateau dihedral & tetrahedral angle residuals, zero self-intersection).

---

## 2. Locked Inputs (SHA-256)

| File | SHA-256 |
| :--- | :--- |
| `structures/baselines/twointor.fe` | `47c50c68889eeb344f84a710c1691d7dcfb38e20c3d2f51f06f598293fd518fd` |
| `structures/baselines/phelanc.fe` | `37ea6f5d180f6597214907530ead65407d1cc691fdb5910dc350f5d5c0b25b0e` |

---

## 3. Exact Metric & Normalization Formulas

For a triply periodic foam with torus period matrix $P \in \mathbb{R}^{3\times 3}$, $V_{\text{torus}} = |\det P|$, $N$ space-filling cells of target equal volume $V_0 = V_{\text{torus}} / N$, and unshared interfacial area $A_{\text{int}}$ (`total_area` in Surface Evolver):
1. **Shared-face average surface area per unit-volume cell (primary metric):**
   $$S_{\text{cell}} = \frac{2 A_{\text{int}}}{N V_0^{2/3}} = \frac{2 A_{\text{int}}}{N^{1/3} V_{\text{torus}}^{2/3}}$$
2. **Unshared interfacial area per unit-volume cell:** $S_{\text{int}} = \frac{1}{2} S_{\text{cell}}$.
3. **Sphere-normalized dimensionless area:** $\mathcal{A} = S_{\text{cell}} / (36\pi)^{1/3}$.
4. **Isoperimetric quotient:** $Q = 36\pi / S_{\text{cell}}^3$.

---

## 4. Exact Surface Evolver Protocol

For each baseline (`twointor.fe`, `phelanc.fe`):
1. **Linear model (`M 1`) ladder:**
   - Start from unmodified datafile (`set body target 0.5` for `twointor.fe`, `set body target 1` for `phelanc.fe`).
   - At each refinement level $r = 0, 1, 2, 3, 4$ (and $r = 5$ for Kelvin):
     - Apply uniform refinement `r` (skip at $r = 0$), optional equiangulation `u` (only where needed; record both pure-`r` and `u`-improved if tested — **primary run uses pure uniform `r` so $h_{r+1} = h_r/2$ cleanly for Richardson extrapolation!**).
     - Relax with `conj_grad on; g 50; hessian_seek; hessian; hessian; hessian;` repeated until $|\Delta A_{\text{int}}| < 10^{-13}$ and `scale` / Newton residual converges.
     - Record: facet count $F$, edge count $E$, vertex count $V$, `total_area`, $S_{\text{cell}}$, $\mathcal{A}$, $Q$, $\max_i |V_i - V_0|$, per-body volumes, per-body pressures, per-body areas, and export `.dmp` + triangulated JSON mesh for $r=3$ (for 3D viewer and independent Python verification).
2. **Quadratic model (`M 2`) ladder:**
   - Reload clean datafile; switch to quadratic mode (`M 2`) at each level $r = 0, 1, 2, 3$ (and $r = 4$ for Kelvin).
   - Relax with `conj_grad on; g 30; hessian_seek; hessian; hessian; hessian;` until $|\Delta A_{\text{int}}| < 10^{-13}$.
   - Record all observables above and compute Richardson extrapolation $S_\infty = (16 S_r - S_{r-1})/15$ (assuming $O(h^4)$ error) and linear Richardson $S_\infty = (4 S_r - S_{r-1})/3$ (assuming $O(h^2)$ error).

---

## 5. Pre-Registered PASS / KILL Gates (Level 1)

| Gate | Criterion | Tolerance / Requirement |
| :--- | :--- | :--- |
| **G1.1 Volume Equality** | $\max_i |V_i - V_0| / V_0$ | $< 10^{-11}$ on every converged level |
| **G1.2 Monotone Convergence** | Linear `M 1` area strictly decreases with $r$ toward `M 2` limit; `M 1` and `M 2` Richardson limits agree | $|S_{\infty, M1} - S_{\infty, M2}| < 10^{-6}$ |
| **G1.3 Independent Python Geometry Check** | Re-parse exported linear mesh (`M 1`, $r=3$) in pure Python (`numpy`): recompute exact signed cell volumes via divergence theorem, exact triangle areas, shared-face doubling factor (= 2.000000000000), periodic wrap closure, and Euler characteristic $\chi = 2$ per cell | Volume & area parity $< 10^{-11}$ vs. Surface Evolver; 0 open boundary edges; $\chi = 2$ for every cell |
| **G1.4 Literature Parity** | Agreement with Reddy et al. (2018) `arXiv:1806.01726` Figs. 7–8 (`BCC: 1.097251`, `A15: 1.093541`) | $|\mathcal{A}_{\text{ours}} - \mathcal{A}_{\text{Reddy}}| < 2 \times 10^{-5}$ |
| **G1.5 Independent Opus Audit (`L3`)** | Claude Code Opus (`xhigh`) independently inspects scripts, raw SE logs, dumped meshes, normalizations, and recomputes volumes/areas without trusting Lead's parser | Explicit PASS verdict logged in `docs/verifications/V1_baselines_audit.md` |

---

## 6. Waivers & Exposure Accounting

- **Declared waivers:** None.
- **Exposure:** This is an oracle certification run (`assay` I5.d) on reference baselines only; zero search candidates are evaluated.
