# Hexagon submission draft

**Title**  A Computer-Assisted Proof of Existence and Quantitative Local Minimality of the Weaire–Phelan Foam with Fixed Period

**Contributor**  Mingyu Jeong · ORCID 0009-0004-7781-2004 · Independent Researcher, South Korea

**License**  CC BY 4.0

## Abstract

Use the plain-text file `abstract.txt`. The web version expands the four local math commands into standard TeX and uses an en dash in the foam name.

```text
Since Weaire and Phelan's 1994 numerical discovery of a cubic eight-cell partition with smaller interfacial area than Kelvin's body-centered cubic foam, both the rigorous existence of the curved Weaire–Phelan Plateau equilibrium and its local area minimality among volume-preserving competitors have remained open. On the fixed cubic three-torus $\mathbb{T}^3 = (\mathbb{R}/2\mathbb{Z})^3$, we give a computer-assisted proof of existence and quantitative $L^1(\mathbb{T}^3)$ local minimality for this equal-volume eight-chamber foam.

We first establish the existence and global embeddedness of a $Pm\bar{3}n$-symmetric constant-mean-curvature Plateau equilibrium $\mathcal{E}^*$ whose certified specific interfacial area lies strictly below that of the curved Kelvin foam, together with symmetry-free coupled-$H^1$ coercivity of its uncut second variation modulo translations. Because non-axisymmetric conical modes at tetrahedral $K_4$ vertices cause curvature blowup and prevent closed-face $C^{2,1}$ regularity, classical normal-graph stability and improved-convergence theorems do not apply. We overcome this obstruction through a stratified nonlinear deformation gauge for $C^{1,\alpha}$ competitors, a global $W^{1,5}(\mathbb{T}^3)$ paired calibration, and a two-stage variational selection argument requiring no a priori almost-minimality assumption on $\mathcal{E}^*$. These yield a quantitative quadratic $L^1(\mathbb{T}^3)$ perimeter-deficit bound across all sufficiently close equal-volume finite-perimeter eight-clusters on $\mathbb{T}^3$, allowing arbitrary topology changes, with equality if and only if the cluster is a rigid torus translate of $\mathcal{E}^*$. All computer-assisted steps rest on reproducible interval-arithmetic certificates over a disclosed trusted computing base; variable-period or supercell stability and global optimality in Kelvin's problem remain open.
```

## Subjects

The [Hexagon taxonomy](https://hexagonmath.org/api/v1/subjects) uses these codes.

- Primary math.DG, Differential Geometry. The theorem concerns constant-mean-curvature sheets and Plateau junctions.
- Review math.AP, Analysis of PDEs. The proof uses elliptic transmission problems on conical sectors.
- Review math.MG, Metric Geometry. The comparison concerns finite-perimeter partitions of a flat torus.

The form allows five MSC 2020 codes. Proposed entries are 49Q05, 49Q20, 53A10, 35J25 and 52C17. The manuscript also lists 65G20 for interval arithmetic.

## Provenance

Proposed text origin is primarily AI-generated (`no-human-author-claimed` in the public schema, a text-origin field). Proposed human understanding is some parts (`some`). The contributor should confirm these declarations and the submission attestations personally.

Mingyu Jeong selected the problem and goals, designed the research framework and the exploration and verification protocols, made the principal decisions, supervised the agents, checked the certificate gates and reproduction results, and made the final publication decision. Large language model agents developed the mathematical arguments, searched for proofs, implemented the verification code, drafted the manuscript and conducted internal audits in isolated sessions. The author takes responsibility for the work and does not claim to have re-derived the complete proof or reviewed all code line by line. Internal AI audits do not constitute human expert peer review. This work has not been peer reviewed.

Round 7 remains FAIL (0/2/2). The subsequent TARGETED_PASS covers clean forward recalculation + extracted S23 replay + independent review of changes and affected consumers. No full cold archive replay or exhaustive independent proof or code review of this revision is claimed. Round 7 sampled the C99 Taylor-model kernels, the inverse harmonic estimates (bound_nu3_harmonic_iv) and the Stage 2 C43 block. The graded seminorms, tame Neumann lift and C43 Gårding transfer were checked for consistency with certificates without independent re-derivation. Historical scripts outside the archive were outside that review.

## Comments

Preprint, not peer reviewed. Zenodo https://doi.org/10.5281/zenodo.25240201 · GitHub https://github.com/rathmango/project-kelvin/releases/tag/v3.0.0-paper3
