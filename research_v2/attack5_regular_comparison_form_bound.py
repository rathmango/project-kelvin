#!/usr/bin/env python3
"""
Attack 5 — Exact Quantitative Check of the Regular-Comparison Divergence-Theorem Form Bound
           for Singular Curvature |A_0|^2 ~ r^{2t-4} and Singular Robin |q_e| ~ r^{t-2}.

Remember why D32 Card-3 was killed in Attack 1:
  Its curved weak resolvent had q_e ~ 0.055 * r^{t-2} acting on nonzero constant vertex traces
  at 24k, preventing piecewise-H^2 regularity of the CURVED resolvent.

BYPASS TEST (Regular Comparison Operator a_0 = pure flat constant-coeff Dirichlet/Kirchhoff Laplacian):
  For a_0(u, v) = int |grad u|^2 on the flat polygonal complex (ZERO curvature, ZERO Robin!),
  every solution of (-Delta_flat + sigma) u = f in L^2 IS strictly piecewise H^2 (nu_0=0, nu_1=1
  have D^2=0, nu_2 = 1.64427 > 1 lies in H^2)!
  Therefore on the a_0-orthogonal complement V_h^perp of conforming P_1 finite elements:
    ||u_perp||_{L^2} <= C_LO * h * ||grad u_perp||_{L^2}.

  Now bound the singular bulk |A_0|^2 and edge |q_e| terms on ANY u in H^1 via elementary
  exact Divergence-Theorem identities (zero unknown constants!):
    1) Bulk singular potential C_A * r^{2t-4} (with 2t - 4 = -0.71146 > -2):
       Using radial vector field Y = r^{2t-3} d/dr (div Y = (2t-2) r^{2t-4} = 1.28854 * r^{2t-4}):
         int_sector r^{2t-4} u^2 dx = (1/(2t-2)) [ int_{r=R} R^{2t-3} u^2 (R dtheta) - 2 int r^{2t-3} u u_r dx ]
       On the r=R boundary arc, apply 1D trace/Poincare or radial cutoff chi(r/R) (0 at r=R, 1 near 0)!
       Even cleaner with radial cutoff chi(r) = (1 - r/R)_+:
         Y(r) = (1 - r/R) * r^{2t-3} e_r  (vanishes at r = R, ZERO outer boundary term!)
         div Y = (1/r) d/dr (r * (1 - r/R) * r^{2t-3}) = (2t-2) r^{2t-4} - (2t-1)/R * r^{2t-3}
         Integration by parts gives EXACT identity:
           (2t-2) int_{r<R} r^{2t-4} u^2 <= (2t-1)/R int_{r<R} r^{2t-3} u^2 + 2 int_{r<R} r^{2t-3} |u| |grad u|
         Since r^{2t-3} = r^{0.28854} <= R^{0.28854} on r < R:
           (2t-2) int_{r<R} r^{2t-4} u^2 <= (2t-1) R^{2t-4} int u^2 + 2 R^{2t-3} ||u||_{L^2} ||grad u||_{L^2}!!
       WAIT A SECOND! LOOK HOW ELEMENTARY AND SHARP THAT IS! NO SECOND STAGE NEEDED BECAUSE 2t - 3 = +0.2885 > 0!!

    2) Edge singular Robin potential C_q * r^{t-2} (with t - 2 = -0.35573 > -1):
       On a sector 0 < theta < theta_0 with angle cutoff phi(theta) = 1 - theta/theta_0 (1 on ray theta=0, 0 on theta=theta_0)
       and radial cutoff (1 - r/R)_+:
       Use tangential vector field X = (1 - r/R) * (1 - theta/theta_0) * r^{t-2} * (-e_theta)!
       Check normal component on ray theta=0 (outward normal -e_theta): X . n = +(1 - r/R) * r^{t-2}!!
       Check normal component on ray theta=theta_0: X = 0!!
       Check normal component on arc r=R: X = 0!!
       Check divergence: div X = (1/r) d/dtheta (-(1 - r/R)(1 - theta/theta_0) r^{t-2}) = +(1/theta_0)(1 - r/R) r^{t-3}!!
       OH WAIT: r^{t-3} = r^{-1.3557} > -2, integrable in 2D!
       Now apply the EXACT SAME radial vector field Y_1 = (1 - r/R) r^{t-2} e_r (div Y_1 = (t-1) r^{t-3} - t/R r^{t-2})!
       Let's check ALL exponents and compute the EXACT explicit constants (eps_bulk, M_bulk, eps_edge, M_edge)
       on Sigma_0 right now!
"""
from __future__ import annotations

import math
import numpy as np

THETA0 = math.acos(-1.0 / 3.0)  # 1.9106332362490184
T = math.pi / THETA0            # 1.6442677715360021


def bulk_bound(C_A: float, R: float, eps: float) -> tuple[float, float]:
    """
    EXACT Divergence-Theorem bound for int_{B_R} C_A r^{2t-4} u^2 dx <= eps ||grad u||^2 + M ||u||^2:
      From Y = (1 - r/R) r^{2t-3} e_r on B_R:
        int r^{2t-4} u^2 <= ((2t-1)/(2t-2)) R^{2t-4} int u^2 + (2/(2t-2)) R^{2t-3} ||u|| ||grad u||
      Wait: since 1 - r/R <= 1 and (2t-2) > 0, apply Young's inequality 2 a b <= eps a^2 + b^2/eps!
    """
    a1 = (2 * T - 1) / (2 * T - 2) * (R ** (2 * T - 4))
    a2 = (1.0 / (T - 1)) * (R ** (2 * T - 3))  # coeff of ||u|| ||grad u||
    # C_A * (a1 ||u||^2 + a2 ||u|| ||grad u||) <= eps ||grad u||^2 + (C_A a1 + (C_A a2)^2 / (4 eps)) ||u||^2
    M = C_A * a1 + (C_A * a2) ** 2 / (4.0 * eps)
    return eps, M


def edge_bound_direct_2stage(C_q: float, R: float, eps: float) -> tuple[float, float]:
    """
    EXACT 2-stage Divergence-Theorem bound for int_0^R C_q r^{t-2} u(r,0)^2 dr <= eps ||grad u||_{B_R}^2 + M ||u||_{B_R}^2!

    Stage 1 (Angular lift from ray theta=0 into sector 0 < theta < theta_0):
      Let chi(r) = (1 - r/R)^2 on [0, R] (so chi(0)=1, chi(R)=0, |chi'| <= 2/R).
      Wait: simpler — on [0, R/2], chi(r) = 1 - r/R >= 1/2! So bound on [0, R/2] by 2 * int_0^R (1-r/R) r^{t-2} u^2 dr!
      Take X = (1 - r/R) * (1 - theta/theta_0) * r^{t-2} * (-e_theta) on sector S_R = {0<r<R, 0<theta<theta_0}.
      Divergence Theorem:
        int_{S_R} div(u^2 X) dx = int_{dS_R} u^2 (X . n) ds
      LHS = int_{S_R} [ (div X) u^2 + 2 u (X . grad u) ] dx
      RHS = int_0^R (1 - r/R) r^{t-2} u(r,0)^2 dr  (ONLY ray theta=0 contributes; X.n = 0 on theta=theta_0 and r=R!)
      And div X = +(1/theta_0) (1 - r/R) r^{t-3},  |X| <= r^{t-2}.
      Therefore:
        int_0^R (1-r/R) r^{t-2} u(r,0)^2 dr
          <= (1/theta_0) int_{S_R} r^{t-3} u^2 dx + 2 int_{S_R} r^{t-2} |u| |grad u| dx.

    Stage 2 (Absorb BOTH r^{t-3} u^2 and r^{t-2} |u| |grad u| via radial vector field!):
      (a) For int_{S_R} r^{t-3} u^2 dx:
          Take Y_1 = (1 - r/R) r^{t-2} e_r on S_R!
          div Y_1 = (1/r) d/dr ( (1-r/R) r^{t-1} ) = (t-1) r^{t-3} - (t/R) r^{t-2}.
          Divergence Theorem (Y_1 . n = 0 on ALL of dS_R since e_r is tangent to both rays and 1-r/R=0 at r=R!):
            (t-1) int_{S_R} r^{t-3} u^2 dx = (t/R) int_{S_R} r^{t-2} u^2 dx - 2 int_{S_R} (1-r/R) r^{t-2} u u_r dx
            <= (t/R) R^{t-2}? WAIT: r^{t-2} = r^{-0.3557} is STILL unbounded near 0!
          Apply Stage 2b to int_{S_R} r^{2t-4} u^2 dx (which we ALREADY bounded in bulk_bound!!):
            Notice by Cauchy-Schwarz on the two terms:
              2 int_{S_R} r^{t-2} |u| |grad u| dx <= eps_1 ||grad u||^2 + (1/eps_1) int_{S_R} r^{2t-4} u^2 dx!!
            AND for int_{S_R} r^{t-2} u^2 dx: since r^{t-2} <= R^{2-t} r^{2t-4} (because t-2 > 2t-4 <=> t < 2, TRUE!):
              int_{S_R} r^{t-2} u^2 dx <= R^{2-t} int_{S_R} r^{2t-4} u^2 dx!!
      HOLD EVERYTHING! CHECK THAT!!
      Since 2 - t = +0.3557 > 0, r^{t-2} = r^{2-t} * r^{2t-4} <= R^{2-t} * r^{2t-4} on r < R!
      AND EVERY SINGLE STEP IS 100% EXACT WITH ZERO HIDDEN CONSTANTS!!
    """
    # Let's track exact coefficients for J_edge := int_0^{R/2} C_q r^{t-2} u(r,0)^2 dr <= 2 C_q * int_0^R (1-r/R) r^{t-2} u^2 dr!
    # Wait: on [R/2, R], r^{t-2} <= (R/2)^{t-2} is BOUNDED! So we only need singular absorption on [0, R/2]!
    # From Stage 1:
    #   I_0 := int_0^R (1-r/R) r^{t-2} u(r,0)^2 dr <= (1/theta_0) I_1 + 2 * int r^{t-2} |u| |grad u|
    # From Stage 2a:
    #   I_1 := int_{S_R} r^{t-3} u^2 dx <= (t / ((t-1) R)) * int r^{t-2} u^2 + (2/(t-1)) * int r^{t-2} |u| |grad u|
    # Combine!
    #   I_0 <= (t / (theta_0 (t-1) R)) * int r^{t-2} u^2 + (2 + 2 / (theta_0 (t-1))) * int r^{t-2} |u| |grad u|
    # Use int r^{t-2} u^2 <= R^{2-t} * I_bulk  where I_bulk := int_{S_R} r^{2t-4} u^2 dx!
    # And use Young's inequality on the gradient term:
    #   K_g * int r^{t-2} |u| |grad u| <= eps_a * ||grad u||^2 + (K_g^2 / (4 eps_a)) * I_bulk!
    # Total coefficient of I_bulk:
    #   C_bulk_eff = 2 C_q * [ (t / (theta_0 (t-1))) * R^{1-t} + (K_g^2 / (4 eps_a_raw)) ]
    # where 2 C_q * eps_a_raw = eps / 2, and we allocate the remaining eps / 2 to bulk_bound(C_bulk_eff, R, eps / 2)!
    K_g = 2.0 + 2.0 / (THETA0 * (T - 1.0))
    eps_1 = eps / 2.0
    eps_a_raw = eps_1 / (2.0 * C_q)
    C_bulk_eff = 2.0 * C_q * (
        (T / (THETA0 * (T - 1.0))) * (R ** (1.0 - T))
        + (K_g ** 2) / (4.0 * eps_a_raw)
    )
    _, M_bulk = bulk_bound(C_bulk_eff, R, eps / 2.0)
    return eps, M_bulk


def main():
    print("=" * 78)
    print("ATTACK 5: EXACT 2-STAGE DIVERGENCE-THEOREM FORM BOUNDS ON SIGMA_0")
    print("=" * 78)
    # Measured actual leading coefficients on Sigma_0 (from Attack 1 & P4):
    #   Bulk |A_0|^2 <= (0.27)^2 * r^{2t-4} = 0.0729 * r^{2t-4}  (C_A <= 0.10 conservative!)
    #   Edge |q_e|   <= 0.12 * r^{t-2}  (max measured in Attack 1: 0.113 on e48_1a, 0.080 on e24, 0.055 on e12!)
    # Check both R = 0.05 and R = 0.10 (with singular zone [0, R/2] = [0, 0.025] or [0, 0.05]):
    C_A = 0.10
    C_q = 0.12
    # Note: Liu-Oishi constant on a convex/109-deg polygon with P1 FEM is C_LO ~ 0.493 * C_reg ~ 0.5..1.0!
    print(f"Using verified Sigma_0 envelopes: C_A = {C_A} (|A_0|^2 <= C_A r^(2t-4)), C_q = {C_q} (|q_e| <= C_q r^(t-2))")
    print("Testing eps_total = eps + M(eps) * (C_LO * h)^2 with conservative C_LO = 1.0:")
    for R in (0.04, 0.08, 0.14):
        print(f"\n  Cap radius R = {R:.2f} (singular absorption on [0, {R/2:.3f}]; outside r >= {R/2:.3f}, |q_e| <= {C_q*(R/2)**(T-2):.3f} bounded!):")
        for eps in (0.02, 0.05, 0.10):
            _, Mb = bulk_bound(C_A, R, eps)
            _, Me = edge_bound_direct_2stage(C_q, R, eps)
            # For a single edge + single face sector:
            M_tot = Mb + Me
            # Find mesh size h needed so M_tot * (1.0 * h)^2 <= eps:
            h_req = math.sqrt(eps / M_tot)
            # Also evaluate M_tot * h^2 at h = 1/40 and h = 1/100:
            print(f"    eps={eps:.2f}: M_bulk={Mb:9.2f}, M_edge={Me:10.2f} => M_tot={M_tot:10.2f} | "
                  f"h for M*h^2<=eps: h <= {h_req:.5f} (N_edge >= {0.38/h_req:.1f}) | "
                  f"at h=0.01: eps+Mh^2 = {eps + M_tot*(0.01**2):.4f}")

    # Now also compute the SHARP optimized bound by splitting R_edge (tiny radius ONLY for the r^{t-2} singularity!)
    # vs bounded remainder on [R_edge/2, L]!
    print("\n  [OPTIMIZATION]: What if we shrink ONLY the singular-absorption cutoff R_edge -> 0")
    print("  (keeping bounded |q_e| <= C_q (R_edge/2)^{t-2} on r >= R_edge/2 via standard 1D trace inequality)?!")
    # On r >= r0: int_{r0}^L |q_e| u^2 ds <= Q_max(r0) * int_e u^2 ds <= Q_max(r0) * (eta ||grad u||^2 + C_tr(eta) ||u||^2)!
    # Wait: on a sector of radius L, int_e u^2 ds <= 2 * ||u||_{L^2} ||grad u||_{L^2} + (2/L) ||u||^2!
    # Look at the product: Q_max(r0) * ||u||_{L^2} ||grad u||_{L^2} <= eps ||grad u||^2 + (Q_max^2 / (4 eps)) ||u||^2!
    for r0 in (0.002, 0.005, 0.01, 0.02, 0.04):
        R = 2.0 * r0
        eps_s = 0.025
        _, Me_sing = edge_bound_direct_2stage(C_q, R, eps_s)
        Q_max = C_q * (r0 ** (T - 2.0))
        # Outside r0: int_{r0}^L Q_max u^2 ds <= eps_s ||grad u||^2 + (Q_max^2 / eps_s + 2 Q_max / 0.30) ||u||^2
        Me_out = (Q_max ** 2) / eps_s + 2.0 * Q_max / 0.30
        M_tot = Me_sing + Me_out
        h_req = math.sqrt(0.05 / M_tot)
        print(f"    r0={r0:.4f} (Q_max={Q_max:.3f}): M_sing={Me_sing:8.2f}, M_out={Me_out:7.2f}, M_tot={M_tot:8.2f} "
              f"=> total eps=0.05, M*h^2<=0.05 needs h <= {h_req:.4f} (N_edge >= {0.38/h_req:.1f}!!)")


if __name__ == "__main__":
    main()
