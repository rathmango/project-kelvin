# P10-C1v2 · Exact Far-End Cone Closure for the 50 Middle Modes & Tight 224-Bit Whole-Edge Upper Gram

## Context & Objective
`P10-C1` achieved four major `[PROVED]` 224-bit breakthroughs (`198`-dim Stieltjes Gram `< 9.64e-44`, `113`/`85` complement `< 5.983e-15 < 3e-14`, Wachspress bijectivity on 3,961 boxes, `441`-col deep tail `< 49.102`, minimum-lift `c_p < 0.398428, c_tr < 5.889e-10`), and **rigorously exposed two concrete gaps** before `P10-C2`:
1. **`[PROVED]` Far-end obstruction on the 50 middle modes:** In `Im24` beyond `|x| >= 700`, the old exponentially decaying `mid` trial leaves an untapered edge residual `> 0.524749`, driving `M_L > 8,093 > 7,418`.
2. **`[OPEN]` Coarse `6.01e142` whole-edge upper bound & `u <= -1850` middle tail:** Using a `10^{70}` worst-case Cauchy envelope on the `mid` polynomial/polar terms prevented a tight upper bound on `G` and pushed the `mid` interior tail cut down to `u <= -1850`.

**Your mission in `P10-C1v2`:** Implement, numerically validate, and unconditionally certify at 224-bit Arb (+ exact 192-bit `flint.fmpz_mat`) the **Unified Far-End Continuous Cone Closure** on the `50` `mid` modes, eliminating BOTH gaps completely so that:
- ALL `797` columns have a **tight, certified, untapered whole-edge upper bound** `||G_edge||_upper` (target `< 0.02`, passing the `Im24` `|x| >= 700` witness and every untapered test!),
- ALL `797` columns share ONE common tail cut at **`u <= -32`** (zero `u <= -1850` middle tail!) with a **joint `791 x 791` Loewner tail upper form** (target `<= 55–60`),
- The repaired frozen factored trial archive `research_v2/cert/c2_trial_design.npz` is ready for `P10-C2` to run the physical interior `Z, F` Grams on `u >= -32` and close $M_{\mathcal{L}} \ll 7,418$!

## Mathematical Architecture of the Repair

Keep the EXACT SAME `P10-C1` certified `198`-dim Stieltjes basis, `113`/`85` active subspace (`5.983e-15 < 3e-14`), `797`-dim input Gram $G_{\mathrm{in}}$, and `356 + 441` split (50 `mid` + 63 `deep` per fiber + 6 scalars).

For each of the **`350` middle edge columns** ($g_m$, indices `0..349` — note the `6` scalar columns `350..355` have zero edge target and need no far cone, though cutting off their non-affine remainder at $u \le -20$ cleanly eliminates their `u <= -1850` tail too!):

1. **Radial-Only Cap Partition $\chi_{\mathrm{far}}(u)$ (ZERO Boundary Commutator!):**
   - In the exact `P6-A` matched Hermite cap coordinates $(r, \theta)$ of each of the 6 vertex sectors (`u = \log r`), define a smooth $C^3$ log-quintic cutoff $\chi_{\mathrm{far}}(u)$:
     - $\chi_{\mathrm{far}}(u) = 0$ for $u \ge -R_0$,
     - $\chi_{\mathrm{far}}(u) = 1$ for $u \le -R_1$,
     - choose $(R_0, R_1)$ cleanly (recommended: **$R_0 = 15, R_1 = 20$**, or tune inside $[-22, -12]$ if even tighter!).
   - Because $\chi_{\mathrm{far}}(u)$ depends ONLY on $u = \log r$ (independent of $\theta$) and in matched Hermite cap coordinates $\partial_\theta$ at $\theta \in \{0, \alpha\}$ IS the exact physical inward conormal $N$, we have **$\partial_N \chi_{\mathrm{far}}(u) \equiv 0$ IDENTICALLY on both arms**!

2. **Repaired Trial Decomposition on the `350` Middle Edge Columns (and `6` Scalar Columns):**
   Write the repaired trial field for any `mid` column $g_m$ as:
   $$u_{\mathrm{trial}}(g_m) \;=\; u_{\mathrm{affine}}(g_m) \;+\; \big(1 - \chi_{\mathrm{far}}(u)\big)\,\tilde{u}_{\mathrm{mid, fit}}(g_m) \;+\; \chi_{\mathrm{far}}(u)\,u_{\mathrm{cone}}(g_m) \;+\; u_{\mathrm{bub, far}}(g_m)$$
   (and for the `6` scalar columns `350..355`, simply $u_{\mathrm{affine}} + (1 - \chi_{\mathrm{far}}(u))\,\tilde{u}_{\mathrm{mid, fit}} + u_{\mathrm{bub, far}}$ with $u_{\mathrm{cone}} = 0$ — or verify if their non-affine part already fits tightly on $u \le -32$!).
   - Here $u_{\mathrm{affine}}(g_m)$ is the exact linear tip motion in each sector (matching endpoint values & first derivatives; zero material norm in $r < 0.14$, zero endpoint-subtracted angle flux; tiny $O(r^{0.64})$ curvature-times-affine strong forcing on $u \le -32$ bounded explicitly in 1 line!).
   - $\tilde{u}_{\mathrm{mid, fit}}(g_m) = u_{\mathrm{mid, fit}}(g_m) - u_{\mathrm{affine}}(g_m)$ is the non-affine `mid` fit solving for the **compactly supported** target $(1 - \chi_{\mathrm{far}}(u))\,Y_m(x)$ (which vanishes identically for $|x| \ge R_1 + 1$ — identical in spirit to `P8-A`'s `[15, 20]` target, now exact and matched!).
   - $u_{\mathrm{cone}}(g_m)$ is the **EXACT SAME** continuous inverse Mellin cone (`Choice A`, `P6-A` Hermite caps + exact recovery) already used on the `441` `deep` columns!
   - $u_{\mathrm{bub, far}}(g_m)$ is a purely **vertical, zero-trace** Dirichlet correction supported compactly on a deep annulus (e.g., $u \in [-R_1 - 5, -R_0 + 5]$, with smooth $C^3$ rims vanishing identically for $u \le -R_1 - 5$, e.g. $u \le -25$!) solving the flat-sector Dirichlet commutator equation
     $$-\Delta_{\mathrm{flat}}\,u_{\mathrm{bub, far}} \;=\; [\Delta_{\mathrm{flat}}, \chi_{\mathrm{far}}]\big(u_{\mathrm{cone}}(g_m) - \tilde{u}_{\mathrm{mid, fit}}(g_m)\big)$$
     (Note: at $u \in [-20, -15]$, $r \le 3\times 10^{-7}$ so the geometry is flat to $r^{0.64} < 7\times 10^{-5}$, and the bubble basis only needs to be solved on the `50` scalar functions per fiber + `6` scalars, factored cleanly in `c2_trial_design.npz`!).
   - **Check continuity & exact incidence at the rim $r = 0.03$:** Since $R_0 \ge 15$, $\chi_{\mathrm{far}}(u) \equiv 0$ everywhere for $r \ge e^{-15} \approx 3\times 10^{-7} \ll 0.01 \ll 0.03$! So on $r \ge e^{-10}$, the `mid` trial is **100% UNCHANGED** from `u_mid, fit` (zero interference with the `[0.01, 0.03]` outer cap rim or bulk Wachspress patch!), AND for ALL **$u \le -25$** (hence $u \le -32$):
     - $(1 - \chi_{\mathrm{far}})\,\tilde{u}_{\mathrm{mid, fit}} \equiv 0$ **IDENTICALLY**,
     - $u_{\mathrm{bub, far}} \equiv 0$ **IDENTICALLY**,
     - ONLY $u_{\mathrm{cone}}(g)$ (plus exact linear $u_{\mathrm{affine}}$) survives — **IDENTICAL** across ALL `791` edge columns!!

3. **Two-Stage Execution (Fast Sanity Gate FIRST, Then Full 224-Bit Certification):**
   - **Stage 1 (Fast Quantitative Gate — check BEFORE expensive 224-bit certification!):**
     Compute float64/high-precision measured diagnostics of the repaired `797`-column trial on:
     - the `Im24` `|x| >= 700` witness (confirm residual drops from `0.5247` to `< 10^{-4}`!),
     - the untapered whole-edge `G` norm across ALL `797` columns (confirm `< 0.01`!),
     - the transition-annulus `[-25, -10]` strong `F` and material `Z` norms (confirm `F_trans < 0.001`, combined `Z < 65`!),
     - the joint `791 x 791` Parseval material tail norm on `u <= -32` (confirm `< 55–60`, giving conditional $M_{\mathcal{L}} \lesssim 5,500 \ll 7,418$!).
     If $(R_0, R_1)$ or the `u_bub, far` bubble basis needs minor tuning (e.g., wider transition width `R_1 - R_0 = 6` or `8`, or `R_0 = 12, R_1 = 18` to keep `Z` minimal and `F` tiny), tune it cleanly in Stage 1 until conditional $M_{\mathcal{L}} < 5,800 \ll 7,418$ with wide margin!
   - **Stage 2 (Unconditional 224-Bit Arb + 192-Bit Exact FLINT Certification):**
     Update your four assigned files (`c2_projector_and_tails.py`, `c2_projector_tails_cert.json`, `c2_trial_design.npz`, `c2_projector_tails_report.md`) to certify unconditionally at 224 bits:
     1. Exact `198`-dim Stieltjes, `113`/`85` complement (`< 3e-14`), `797`-dim $G_{\mathrm{in}}$, Wachspress bijectivity, minimum-lift $(c_p, c_{\mathrm{tr}})$, and `5` tip scalar rows (reusing `P10-C1`'s already-proved logic!).
     2. **Joint `797 x 797` Loewner tail upper form on $u \le -32$** (ALL `791` edge columns use the exact same single cone operator on $u \le -32$, zero `u <= -1850` gap, plus the tiny exact affine-curvature strong tail for `mid`!), certifying material tail `< 58` (expected `~49–55`), strong tail `< 1e-5`, angle tail `< 1e-5`, volume tail `< 1e-25`!
     3. **TIGHT 224-bit untapered whole-edge upper Gram $G_{\mathrm{edge}}$** on ALL `797` columns (target `||G_edge||_upper < 0.05`, NOT `10^{142}`!!):
        - Actually evaluate the physical trial angle flux on the finite window `|x| <= 32` using `P9-A`'s certified welded boundary panels + factored basis synthesis + exact 192-bit `flint.fmpz_mat` Gram (`C^T G_\Phi C`) + exact continuous Fourier moments on `[0, K]` + exact `(1+K^2)^{-1/2} H^2` tail (ZERO FFT, ZERO taper loophole!).
        - Combine with the exact canceled infinite-end (`|x| >= 32`) localized angle tail (`< 1e-5`) and the exact `5` tip scalar rows!
        - Also retain and report the `Im24` `|x| >= 700` witness check on the repaired trial to confirm `[PROVED]` elimination of the prior obstruction!
     4. Freeze the complete repaired factored trial design into `research_v2/cert/c2_trial_design.npz` (documenting the exact schema for `P10-C2`, including `chi_far` and `u_bub, far` factored basis definitions!) and replay with `--verify` to confirm byte-for-byte deterministic reproduction!

## Scope & Hygiene Rules
- Modify ONLY your four files: `research_v2/cert/c2_projector_and_tails.py`, `research_v2/cert/c2_projector_tails_cert.json`, `research_v2/cert/c2_trial_design.npz`, `research_v2/cert/c2_projector_tails_report.md`.
- Do NOT touch `P10-A` or `P10-B` files (running concurrently!). Default `--workers 6` while concurrent workers run (up to `12`–`14` if desired once CPU is free).
- ZERO `/Users/...` home paths, ZERO private IDs, fail-closed assertions, outward rounding, `--verify` deterministic replay.
