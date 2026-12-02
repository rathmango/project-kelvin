# Debate D5 — Final Converged Decision Summary (Post-Cycle 3B -> Cycle 4 Roadmap)

**Date:** 2026-12-03 UTC  
**Participants:** Lead Researcher (Gemini 4 Neon XHigh) & Abduction Debate Partner (Gemini 4 Carbon High, persistent Orca Run `run_4a2574d28cf5`, Stage 1 `dispatch:ctx_d894e8932458` -> Stage 2 `dispatch:ctx_58b41c4484cc`).  
**Protocol Compliance:** Strict Two-Stage Zero-Anchoring Abduction (`AGENTS.md` Rule 1) AND strict Publication–Research Context Firewall (`docs/RESEARCH_PROTOCOL.md` §5): Stage 1 input (`D5_stage1_raw_facts.md`) contained exclusively verified Cycles 1–3B measurements, proofs, and open gates (`C001–C036`, `V4A`, `V4B`), with zero mention of publication framing or Lead-proposed tracks.

---

## 1. Provenance Separation (Stage 1 Raw Facts vs. Partner-Originated vs. Lead-Originated)

### Partner-Originated Quantitative Insights (Unanchored Stage 1, `D5_stage1_carbon_raw.md`)
1. **Exact Stoichiometric & Energetic Identification of `N56` (`[E]` derived from `[V]`):**
   - $(12, 22, 4)_{N56} = (10, 16, 4)_{\sigma} + (2, 6, 0)_{\text{A15}}$, $N_{\text{prim}}/2 = 19 = 8(3/2) + 7$, basal stacking prediction $c/a = 76/8 = 9.500$ vs. archived $9.45328$, and excess area per $Z_{15}$ cell $(S_{N56} - S_{\text{WP}})/x_{15} = +0.05378\text{--}0.05384$ — lying **directly on the Sadoc–Mosseri `s^k t` defect line** (`+0.05375..+0.05391`). Thus `N56` is the $k=3/2$ $4_1$-screw intergrowth between `sigma` ($k=1$) and `s2t` ($k=2$), closing the anisotropic TCP mystery structurally.
2. **Positive $S^3$ Curvature vs. Flat $\mathbb{T}^3$ Quad-Isomer Recruitment:**
   - `S8-B 1A` (`80×Z12 + 2×Z13 + 12×Z14`, `85.1%` $Z_{12}$, $\langle F \rangle_{\text{int}} = 12.2766$) closes as a compact PL 3-ball by exploiting positive $\{5,3,3\}$ Regge curvature, whereas both real flat-$\mathbb{T}^3$ $Z_{13}$-bearing foams (`N12_f13_0`, `P42a`) exited $\mathcal{A}_{\mathrm{pure}}$ via quad-bearing $Z_{14}(2,8,4)$ / $Z_{14}(1,10,3)$ compensators.
3. **Sharply Concave Quad-Density Step-Jump & Unprobed Dilute Regime:**
   - Verified benchmarks jump $+0.01491$ from $\langle f_4 \rangle = 0$ (`A15`) to $\langle f_4 \rangle = 1.00$ (`N12_f13_0`), then add only $+0.00303$ across a $6\times$ increase to $\langle f_4 \rangle = 6.00$ (`Kelvin`), while the dilute $0 < \langle f_4 \rangle \ll 1$ regime ($N > 16$) remains unprobed.

### Lead Cross-Challenges & Mutual Kills (Stage 2, `D5_stage2_lead_challenge.md` & `D5_stage2_carbon_reply.md`)
Five ideas from *both* partners were rigorously **KILLED** during Stage 2 convergence:
1. **KILLED (Carbon Stage 1):** Unrestricted local-ball SAT proof for `{Z12, Z14}` rigidity — Carbon explicitly verified a `6×Z12` belt around a `Z14–Z14` hex pair (`Z12–Z12` allowed) reproducing the $\{5,3,3\}$ positive-curvature trap of `S8-B 1A`. Local SAT is scoped strictly to `no-Z12-Z12`; unrestricted periodicity uses exact $\mathbb{T}^3$ zipper + twin slabs.
2. **KILLED (Carbon Stage 1):** Ad-hoc $\Delta N = 0$ T1 hand-crafting inside `A15` supercells — Cycle 2 `S5B` (`C021`) showed $\Delta N = 0$ T1 defects lack topological protection and unzip back to `A15`. Replaced by topologically protected $\Delta N = \pm 1$ canonical 0D point defects ($N = 31, 33, 63, 65$).
3. **KILLED (Lead Stage 2):** 3D Voxel Volume-Preserving MBO (`64^3–96^3`) + multi-material `.fe` extraction — anti-pinning diffusion blur ($\sigma \gtrsim 2\Delta x \approx 0.06\text{--}0.09$) washes out short foam edges ($0.02\text{--}0.15$), introduces 8-phase cubic voxel corners, and duplicates Surface Evolver's exact grid-free Plateau solver. Rescued instead via **co-adapted primal coordinates + Laplacian-smoothed topology-locked SE (`NO t; NO o;`)**.
4. **KILLED (Carbon Stage 1):** Wyckoff expansion ($>5$ orbits, $c/a > 4.5$) and exact-rational `r3` PL cert on `N56` — rendered redundant by the `N56 = sigma + A15` (`+0.0538 x_15`) intergrowth law.
5. **KILLED (Cycle 3B / Stage 1):** Pushing `S8-B` `{Z12, Z13_iso_0, Z14}` brute-force periodic zipper runs across `1,094+` capped tuples in $N = 15..28$.

---

## 2. Converged Cycle 4 Roadmap (3 Tightly Scoped, Fail-Fast Specs)

| Spec | Core Scientific Target | Fail-Fast Gate (`G0`) | Decisive `PASS` / `KILL` Outcomes |
| :--- | :--- | :--- | :--- |
| **`S11` (`C4-1`)** | **Pure `{Z12(0,12,0), Z14(0,12,2)}` Space-Fullerene Rigidity & Twin Probe** (`H-Obs-2` vs. `H-Comb-Alt`) | `G0-1a` primary literature check (Delgado-Friedrichs/O'Keeffe, Dutour Sikirić/Deza/Shtogrin) + `G0-1b` 10-min `no-Z12-Z12` local SAT (with multi-merger check) & unrestricted $N \in [10, 36]$ periodic zipper | **Deductive `PASS`:** Lean 4 arbitrary-$N$ isolated-$Z_{12}$ `A15` rigidity theorem (`Z14Unique` + `A15NoZ12Z12Rigidity`) + uncapped unrestricted $\mathbb{T}^3$ uniqueness through $N^* \ge 28$. **Discovery `PASS`:** Any non-`A15` `{Z12, Z14}` ($f_4=0, x_{15}=0$) witness relaxed in SE `p4/r2`. |
| **`S12` (`C4-2`)** | **Topologically Protected 3D `A15` 0D Point-Defect Spectroscopy** ($N \in \{31, 33, 63, 65\}$; `H-Geom-1` vs. `H-Null-1`, `H-Art-2` vs. `H4.1`) | `G0-2` reproduce $2\times 2\times 1$ / $2\times 2\times 2$ `A15` (`< 1e-7`) and 2D `s3t` ($N=31$, $\Delta E_{\text{wall}} = +0.10770$) | **Record `PASS`:** Any embedded defect with $\Delta E_{\text{def}} < -10^{-5}$ ($S < 5.288338$). **Stability/Landscape `PASS`:** Exact 3D `Vac-Z12`, `Vac-Z14`, `Int-V1`, `Int-V2` $\Delta E_{\text{def}} > 0$ spectrum deciding dilute non-TCP survival (`H-Art-2`) vs. quad expulsion (`H4.1`) with strict dilution accounting. |
| **`S13` (`C4-3`)** | **Clean `S9-B` Audit Closure** (~30 min total: co-adapted topology-locked non-regular test + 15-min bug-fixed `L-BFGS-B` Wyckoff `#194/#131/#214` + `44` families) | `G0-3A` Tier-3 lifting LP on `s9b_nr_014`'s relaxed centroids; `G0-3B` unit-test repaired `#194` (`C14`), `#131`, `#214` | **Clean `G9-B` `KILL`:** Zero embedded Tier-3 survivors $< 5.305$ + zero standalone Wyckoff basins $< 5.2920$ (TCP) / $< 5.3020$ (non-TCP) across $\ge 120$ valid bug-free families -> permanently retire `V4B` `B6`/`B8`. |

---

## 3. Readiness Status
Debate `D5` has converged cleanly. Cycle 4 specs (`S11`, `S12`, `S13`) are ready to be sealed in `docs/specs/` and executed upon user approval.
