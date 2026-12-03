#!/usr/bin/env python3
"""
Standalone Zero-Dependency Exact Rational Certificate Verifier for Spec S15 Part A.

Uses ONLY Python standard library (`json`, `fractions.Fraction`, `pathlib`, `sys`) —
ZERO floating-point arithmetic, ZERO numpy/scipy/mpmath dependencies.

Independently verifies from `experiments/results/S15_partA_a15_level5_cert.json`:
  1. Exact rational cubic p_3(dw) = V_12(dw) - 1 has strict opposite signs at
     [dw_lo, dw_hi], width < 10^-100, and c = 5/8 - dw/2 > 0 on the entire bracket
     (guaranteeing p_3'(dw) < 0 everywhere on [dw_lo, dw_hi], hence a unique root).
  2. Exact rational LDL^T factorization of H_mid - rho * I for N=8 (26x26) AND ALL 8
     Z_2^3-Hadamard Bloch sectors of N=64 (194x194, with the global off-block
     Gershgorin bound folded into rho), verifying EVERY pivot D_ii > 0 and exact
     identity L D L^T == H_mid - rho * I in exact Q!
  3. Exact rational generalized-eigenvalue LDL^T verification of the certified
     physical orthonormal-basis minimum eigenvalue lower bounds:
       H_mid - rho * I - lambda_lb * diag(col_norm_sq) > 0
     for N=8 and all 8 Bloch sectors of N=64!
"""
from __future__ import annotations

import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CERT_PATH = ROOT / "experiments" / "results" / "S15_partA_a15_level5_cert.json"


def ldlt_exact_q(M: list[list[Fraction]]) -> tuple[list[list[Fraction]], list[Fraction]]:
    n = len(M)
    for i in range(n):
        if len(M[i]) != n:
            raise AssertionError("Non-square matrix")
        for j in range(i + 1, n):
            if M[i][j] != M[j][i]:
                raise AssertionError(f"Non-symmetric matrix at ({i},{j})")
    L = [[Fraction(1) if i == j else Fraction(0) for j in range(n)] for i in range(n)]
    D = [Fraction(0)] * n
    for j in range(n):
        s = M[j][j]
        for k in range(j):
            s -= L[j][k] * L[j][k] * D[k]
        if s <= 0:
            raise AssertionError(f"Non-positive pivot at index {j}: D[{j}] = {s}")
        D[j] = s
        for i in range(j + 1, n):
            s_ij = M[i][j]
            for k in range(j):
                s_ij -= L[i][k] * L[j][k] * D[k]
            L[i][j] = s_ij / D[j]
    # Reconstruct L D L^T and assert exact entrywise equality in Q
    for i in range(n):
        for j in range(i, n):
            val = Fraction(0)
            for k in range(min(i, j) + 1):
                val += L[i][k] * D[k] * L[j][k]
            if val != M[i][j]:
                raise AssertionError(f"Exact L D L^T reconstruction mismatch at ({i},{j})")
    return L, D


def verify_block(block: dict, expected_extra_off: Fraction | None = None) -> None:
    name = block["name"]
    n = block["dim"]
    H_mid = [[Fraction(x) for x in row] for row in block["H_mid_q"]]
    assert len(H_mid) == n
    R_q = [[Fraction(x) for x in row] for row in block["R_q"]]
    assert len(R_q) == n
    row_sums_R = []
    for i in range(n):
        assert len(R_q[i]) == n
        for j in range(n):
            assert R_q[i][j] >= 0 and R_q[i][j] == R_q[j][i], f"Invalid R_q at ({i},{j}) in {name}"
        row_sums_R.append(sum(R_q[i]))
    rho_in = Fraction(block["rho_in_block"])
    assert max(row_sums_R) == rho_in, f"rho_in mismatch vs R_q row sums in {name}"
    assert max(max(row) for row in R_q) == Fraction(block["R_max_entry_q"])
    rho_off = Fraction(block["rho_extra_off_block"])
    rho_tot = Fraction(block["rho_total"])
    assert rho_tot == rho_in + rho_off
    if expected_extra_off is not None:
        assert rho_off == expected_extra_off
    # Verify positivity H_mid - rho_tot * I > 0 and exact match to stored L_pos_q and D_pos_q!
    M_pos = [
        [H_mid[i][j] - (rho_tot if i == j else Fraction(0)) for j in range(n)]
        for i in range(n)
    ]
    L_pos, D_pos = ldlt_exact_q(M_pos)
    D_stored = [Fraction(x) for x in block["D_pos_q"]]
    L_stored = [[Fraction(x) for x in row] for row in block["L_pos_q"]]
    assert D_pos == D_stored, f"Stored D_pos_q mismatch in {name}"
    assert L_pos == L_stored, f"Stored L_pos_q mismatch in {name}"
    # Verify certified raw lambda_min lower bound
    lam_raw = Fraction(block["certified_raw_lambda_min_lb"])
    assert lam_raw > 0
    M_raw = [
        [H_mid[i][j] - (lam_raw + rho_tot if i == j else Fraction(0)) for j in range(n)]
        for i in range(n)
    ]
    ldlt_exact_q(M_raw)
    # Verify certified physical orthonormal-basis lambda_min lower bound
    pinfo = block["physical_orthonormal_spectrum"]
    assert pinfo is not None
    cn2 = pinfo["col_norm_sq"]
    lam_phys = Fraction(pinfo["certified_phys_lambda_min_lb"])
    assert lam_phys > 0 and len(cn2) == n
    M_phys = [
        [H_mid[i][j] - (rho_tot + lam_phys * cn2[i] if i == j else Fraction(0)) for j in range(n)]
        for i in range(n)
    ]
    ldlt_exact_q(M_phys)
    print(
        f"  [OK] {name:16s} ({n:2d}x{n:2d}): exact Q LDL^T PASS | "
        f"phys lambda_min >= {float(lam_phys):.9f} | rho = {float(rho_tot):.3e}"
    )


def main() -> None:
    cert_file = Path(sys.argv[1]) if len(sys.argv) > 1 else CERT_PATH
    data = json.loads(cert_file.read_text())
    print(f"Pure-stdlib exact Q verification of {cert_file.name}:")

    # 1. Exact cubic root bracket verification
    cub = data["G0_15_exact_cubic"]
    c3, c2, c1, c0 = [Fraction(x) for x in cub["p3_coeffs_desc_dw3_to_dw0"]]
    K = Fraction(cub["K_exact"])
    lo = Fraction(cub["dw_bracket_lo"])
    hi = Fraction(cub["dw_bracket_hi"])
    assert hi > lo and (hi - lo) < Fraction(1, 10**100)
    assert K > 0 and Fraction(5, 8) - hi / 2 > 0
    # Verify p_3(x) == K * (5/8 - x/2)^3 - 1 identically at 4 points (degree 3 polynomial!)
    for test_x in (Fraction(0), Fraction(1), Fraction(-1), Fraction(1, 2)):
        lhs = ((c3 * test_x + c2) * test_x + c1) * test_x + c0
        rhs = K * (Fraction(5, 8) - test_x / 2) ** 3 - 1
        assert lhs == rhs, f"Cubic identity failed at x={test_x}"
    p_lo = ((c3 * lo + c2) * lo + c1) * lo + c0
    p_hi = ((c3 * hi + c2) * hi + c1) * hi + c0
    assert p_lo > 0 and p_hi < 0
    print(f"  [OK] Exact rational cubic p_3(dw) = ({K})*(5/8 - dw/2)^3 - 1: bracket width < 10^-100, sign change VERIFIED")

    # 2. Verify N=8 (26x26) exact Q LDL^T
    verify_block(data["N8_26DOF_certificate"]["block"], expected_extra_off=Fraction(0))

    # 3. Verify ALL 8 Bloch sectors of N=64 (194x194) exact Q LDL^T & full off-block row bounds
    n64 = data["N64_194DOF_certificate"]
    off_rows = [Fraction(x) for x in n64["off_block_row_bounds_q"]]
    assert len(off_rows) == 194 and all(v >= 0 for v in off_rows)
    rho_off = Fraction(n64["rho_off_block_global_q"])
    assert max(off_rows) <= rho_off, "rho_off_block_global_q < max(off_block_row_bounds_q)"
    sectors = n64["sectors"]
    assert len(sectors) == 8
    total_dim = sum(s["dim"] for s in sectors)
    assert total_dim == 194, f"Expected total dim 194, got {total_dim}"
    for sec in sectors:
        verify_block(sec, expected_extra_off=rho_off)

    print("ALL EXACT RATIONAL (fractions.Fraction) CERTIFICATES VERIFIED 100% CLEANLY!")


if __name__ == "__main__":
    main()
