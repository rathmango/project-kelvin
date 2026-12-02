#!/usr/bin/env python3
"""
Spec S2 (C1-1) — Metric-Free Periodic Laguerre-to-Evolver Audit of
Frank-Kasper Phases (H2: A15 shear, sigma, H, Z, C14, C15; resolves Reddy Footnote 7)
and Sadoc-Mosseri Periodic Square-Triangle Intergrowths s^k t (H5: k=0..4, x_15 -> 0+).
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

from laguerre_periodic import (
    SPHERE_AREA,
    compute_power_diagram,
    export_to_fe,
    relax_fe_in_evolver,
    solve_equal_volume_laguerre,
)
from verify_mesh_geometry import unwrap_and_verify

ROOT = Path(__file__).resolve().parents[2]
CAND_STRUCT_DIR = ROOT / "structures" / "candidates"
RESULTS_DIR = ROOT / "experiments" / "results"
CAND_RES_DIR = RESULTS_DIR / "candidates"


# ---------------------------------------------------------------------------
# 1. Exact Sadoc-Mosseri (arXiv:1609.01624 Fig. 3) 4-Layer Square-Triangle
#    Z16-Free Decorator (generates A15, Z, H, sigma, and arbitrary s^k t)
# ---------------------------------------------------------------------------

def decorate_square_triangle_tiling(
    P2d: np.ndarray,
    verts2d: np.ndarray,
    edges_spec: list[tuple[int, int, tuple[int, int]]],
    triangles_spec: list[list[tuple[int, tuple[int, int]]]],
    squares_spec: list[list[tuple[int, tuple[int, int]]]],
    c_height: float = 1.0,
    sq_disp: float = 0.25,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Universal Sadoc-Mosseri Z16-free 4-layer decorator.
    P2d: 2x2 lattice matrix (rows a0, a1 in xy plane)
    verts2d: V x 2 Cartesian coordinates in xy plane
    edges_spec: list of (vi, vj, (sx, sy)) unique undirected periodic edges
    triangles_spec: list of 3-tuples [(v0, sh0), (v1, sh1), (v2, sh2)] in CCW order
    squares_spec: list of 4-tuples [(v0, sh0), (v1, sh1), (v2, sh2), (v3, sh3)] in CCW order
    Returns (frac_sites N x 3, P 3 x 3 scaled to |det P| = N).
    """
    P2d = np.asarray(P2d, dtype=np.float64)
    P2inv = np.linalg.inv(P2d)

    def edge_is_black(vec2: np.ndarray) -> bool:
        """
        Color edge modulo pi/3:
        BLACK (True) if angle ~ 0, 60, 120 deg (mod 180)
        GREY (False) if angle ~ 30, 90, 150 deg (mod 180)
        """
        ang = math.atan2(float(vec2[1]), float(vec2[0])) % (math.pi / 3.0)
        # Distance to 0 or pi/3 vs pi/6
        d_black = min(ang, (math.pi / 3.0) - ang)
        d_grey = abs(ang - math.pi / 6.0)
        return d_black < d_grey

    def pt2(v_idx: int, sh: tuple[int, int]) -> np.ndarray:
        return verts2d[v_idx] + sh[0] * P2d[0] + sh[1] * P2d[1]

    sites_3d = []

    # Secondary layers: z = 1/4 and z = 3/4 at all tiling vertices (Z14)
    for v in verts2d:
        sites_3d.append([v[0], v[1], 0.25 * c_height])
        sites_3d.append([v[0], v[1], 0.75 * c_height])

    # Primary layers on edge midpoints (Z12): BLACK -> z=1/2, GREY -> z=0
    for vi, vj, sh in edges_spec:
        p1 = verts2d[vi]
        p2 = pt2(vj, sh)
        mid = 0.5 * (p1 + p2)
        z = 0.5 * c_height if edge_is_black(p2 - p1) else 0.0
        sites_3d.append([mid[0], mid[1], z])

    # Primary layers inside triangles (Z15): GREY tri -> z=1/2, BLACK tri -> z=0
    for tri in triangles_spec:
        pts = [pt2(vi, sh) for vi, sh in tri]
        cen = (pts[0] + pts[1] + pts[2]) / 3.0
        # All 3 edges of a triangle share the same parity
        is_blk = edge_is_black(pts[1] - pts[0])
        z = 0.0 if is_blk else 0.5 * c_height
        sites_3d.append([cen[0], cen[1], z])

    # Primary layers inside squares (4 x Z14):
    # - 2 atoms at z=1/2 displaced inward by sq_disp from the two GREY edge midpoints
    # - 2 atoms at z=0   displaced inward by sq_disp from the two BLACK edge midpoints
    for sq in squares_spec:
        pts = [pt2(vi, sh) for vi, sh in sq]
        black_mids = []
        grey_mids = []
        for k in range(4):
            p1, p2 = pts[k], pts[(k + 1) % 4]
            mid = 0.5 * (p1 + p2)
            if edge_is_black(p2 - p1):
                black_mids.append(mid)
            else:
                grey_mids.append(mid)
        assert len(black_mids) == 2 and len(grey_mids) == 2, f"Square parity mismatch: {len(black_mids)}, {len(grey_mids)}"
        # Displace along segment connecting opposite edge midpoints
        g0, g1 = grey_mids
        b0, b1 = black_mids
        sites_3d.append([*(g0 + sq_disp * (g1 - g0)), 0.5 * c_height])
        sites_3d.append([*(g1 + sq_disp * (g0 - g1)), 0.5 * c_height])
        sites_3d.append([*(b0 + sq_disp * (b1 - b0)), 0.0])
        sites_3d.append([*(b1 + sq_disp * (b0 - b1)), 0.0])

    P3 = np.zeros((3, 3), dtype=np.float64)
    P3[:2, :2] = P2d
    P3[2, 2] = c_height
    N = len(sites_3d)
    P3inv = np.linalg.inv(P3)
    frac = np.mod(np.array(sites_3d, dtype=np.float64) @ P3inv, 1.0)
    # Rescale P3 uniformly so |det P3| = N (target volume per cell = 1.0)
    scale = (N / abs(float(np.linalg.det(P3)))) ** (1.0 / 3.0)
    return frac, P3 * scale


def build_skt_intergrowth(k_squares: int, c_height: float = 1.0, tri_y_scale: float = 1.0, sq_y_scale: float = 1.0, sq_disp: float = 0.25) -> tuple[np.ndarray, np.ndarray]:
    """
    Build exact Sadoc-Mosseri periodic `s^k t` stripe intergrowth (k square rows + 1 triangle row).
      k=0 -> Z phase (N=7)
      k=1 -> H phase primitive cell (N=15)
      k=2 -> s2t intergrowth (N=23)
      k=3 -> s3t intergrowth (N=31)
      k=4 -> s4t intergrowth (N=39)
    Note: allows independent y-stretching of square rows (sq_y_scale) and triangle row (tri_y_scale)
    and vertical height c_height for full metric relaxation!
    """
    h_sq = 1.0 * sq_y_scale
    h_tri = (math.sqrt(3.0) / 2.0) * tri_y_scale
    y_total = k_squares * h_sq + h_tri

    # Vertices: row 0 at y=0, ..., row k at y = k*h_sq (triangle row sits from y=k*h_sq to y_total with x-shift +0.5)
    verts2d = np.array([[0.0, r * h_sq] for r in range(k_squares + 1)], dtype=np.float64)
    P2d = np.array([[1.0, 0.0], [0.5, y_total]], dtype=np.float64)

    edges = []
    # Horizontal edges on every row r=0..k
    for r in range(k_squares + 1):
        edges.append((r, r, (1, 0)))
    # Vertical edges of square rows r=0..k-1
    for r in range(k_squares):
        edges.append((r, r + 1, (0, 0)))
    # Two diagonal edges of the triangle row connecting row k to row 0 (shifted by +a1 = (0.5, y_total)):
    #   From (0, k*h_sq) to (0.5, y_total) = v0 + (0, 1)
    #   From (1, k*h_sq) to (0.5, y_total) -> equivalently from v_k to v0 + (-1, 1) = (-0.5, y_total)
    edges.append((k_squares, 0, (0, 1)))
    edges.append((k_squares, 0, (-1, 1)))

    # Squares: row r to r+1
    squares = []
    for r in range(k_squares):
        squares.append([(r, (0, 0)), (r, (1, 0)), (r + 1, (1, 0)), (r + 1, (0, 0))])

    # Two alternating triangles in the triangle row (all BLACK edges!):
    #   Up triangle:   (v_k, (0,0)), (v_k, (1,0)), (v_0, (0,1))
    #   Down triangle: (v_k, (0,0)), (v_0, (0,1)), (v_0, (-1,1))
    triangles = [
        [(k_squares, (0, 0)), (k_squares, (1, 0)), (0, (0, 1))],
        [(k_squares, (0, 0)), (0, (0, 1)), (0, (-1, 1))],
    ]
    return decorate_square_triangle_tiling(P2d, verts2d, edges, triangles, squares, c_height=c_height, sq_disp=sq_disp)


def build_sigma_phase(c_over_a: float | None = None, sq_disp: float = 0.25) -> tuple[np.ndarray, np.ndarray]:
    """
    Build exact Frank-Kasper sigma phase (P4_2/mnm, N=30) via Sadoc-Mosseri decoration
    of the Archimedean 3^2.4.3.4 square-triangle tiling!
    Exact ideal square-triangle tiling side length: a = sqrt(2 + sqrt(3)) = 1.931851652578...
    (c = 1.0 -> a/c = 1.93185; Reddy et al. Fig. 10 alloy XRD uses a/c = 1.90).
    """
    # Construct exact 3^2.4.3.4 periodic unit cell with 4 vertices in a square of side L = sqrt(2 + sqrt(3))
    # Rotated so edges align cleanly at 0, 30, 60, 90, 120, 150 deg (matching Fig. 3 top-right!)
    # Basis vectors of the 3^2.4.3.4 square lattice:
    #   Let square 0 have edges along 0 deg (1,0) and 90 deg (0,1), corners:
    #     v0 = (0, 0), v1 = (1, 0), v2 = (1, 1), v3 = (0, 1) -> Wait: in 3^2.4.3.4, a0 = (1 + sqrt(3)/2, 1/2), a1 = (-1/2, 1 + sqrt(3)/2)!
    #   Verify! ||a0|| = sqrt((1 + sqrt(3)/2)^2 + 1/4) = sqrt(1 + sqrt(3) + 3/4 + 1/4) = sqrt(2 + sqrt(3))!
    #   a0 . a1 = -(1+sqrt(3)/2)/2 + (1+sqrt(3)/2)/2 = 0 (exact square lattice)!
    #   Check the 4 vertices in one unit cell:
    #     v0 = (0, 0)
    #     v1 = (1, 0)
    #     v2 = (1, 1)
    #     v3 = (0, 1)
    #   Check neighbor distances across periodic images:
    #     v1 + a1 = (0.5, 1 + sqrt(3)/2) -> distance to v2=(1,1) is sqrt(0.25 + 3/4) = 1.0! And to v3=(0,1) is 1.0!
    #     THAT FORMS AN EQUILATERAL TRIANGLE ABOVE SQUARE (v0,v1,v2,v3)!!
    #     Check v3 + a0 = (1 + sqrt(3)/2, 1.5) -> distance to v1=(1,0)? No, distance to v2=(1,1) is sqrt(3/4 + 1/4) = 1.0!
    #     Check v0 + a0 = (1 + sqrt(3)/2, 0.5) -> distance to v1=(1,0) is 1.0, to v2=(1,1) is 1.0!
    #     THAT FORMS AN EQUILATERAL TRIANGLE TO THE RIGHT OF SQUARE (v0,v1,v2,v3)!!
    #     Check the remaining gap: (v2=(1,1), v0+a0=(1+s3/2,0.5), v3+a0=(1+s3/2,1.5)? Wait:
    #       v1+a1 = (0.5, 1+s3/2), v0+a0+a1 = (0.5+s3/2, 1.5+s3/2)!
    #       Let's check square 2: vertices v2=(1,1), v0+a0=(1+s3/2, 0.5), v1+a1+a0? Wait:
    #       v0+a0 - v2 = (s3/2, -0.5) (angle -30 deg = 150 deg, GREY!)
    #       v1+a1 - v2 = (-0.5, s3/2) (angle 120 deg, BLACK!) -> wait: perpendicular! dot = -s3/4 - s3/4 != 0!
    #       Wait: (s3/2, -0.5) . (0.5, s3/2) = 0!! Look at v3+a0 vs v1+a1:
    #       v1+a1 = (0.5, 1+s3/2). What is v2 + (0.5, s3/2)? (1.5, 1+s3/2) = v1 + a1 + (1,0)? No, let's check v0 + a1 = (-0.5, 1+s3/2)!
    #       v3 + a0 = (1+s3/2, 1.5) -> v3 + a0 - v2 = (s3/2, 0.5) (angle 30 deg, GREY!)
    #       v3 + a0 - (v0+a0) = (0, 1) -> Wait: v0=(0,0) to v3=(0,1) is (0,1).
    #   Let's check the EXACT 4 vertices of the 3^2.4.3.4 square unit cell cleanly:
    s3_2 = math.sqrt(3.0) / 2.0
    P2d = np.array([[1.0 + s3_2, 0.5], [-0.5, 1.0 + s3_2]], dtype=np.float64)
    # 4 vertices forming square 1 (edges along 0 deg & 90 deg)
    verts2d = np.array(
        [
            [0.0, 0.0],
            [1.0, 0.0],
            [1.0, 1.0],
            [0.0, 1.0],
        ],
        dtype=np.float64,
    )
    # Check ALL unit-length edges in this 4-vertex periodic lattice!
    # Square 1: (0,0)-(1,0)-(1,1)-(0,1) -> 4 edges (0-1, 1-2, 2-3, 3-0)
    # Right BLACK triangle on edge (1-2): apex = v0 + a0 = (1+s3/2, 0.5). Edges: (1 -> 0+(1,0)), (2 -> 0+(1,0))!
    #   Wait: v1=(1,0) to v0+a0=(1+s3/2, 0.5) has vector (s3/2, 0.5) = 30 deg (GREY)!
    #   v2=(1,1) to v0+a0=(1+s3/2, 0.5) has vector (s3/2, -0.5) = 150 deg (GREY)!
    #   v1=(1,0) to v2=(1,1) has vector (0, 1) = 90 deg (GREY)! -> ALL 3 EDGES GREY! (GREY triangle #1!)
    # Top BLACK triangle on edge (3-2): apex = v1 + a1 = (0.5, 1+s3/2).
    #   v3=(0,1) to (0.5, 1+s3/2) = (0.5, s3/2) = 60 deg (BLACK)!
    #   v2=(1,1) to (0.5, 1+s3/2) = (-0.5, s3/2) = 120 deg (BLACK)!
    #   v3=(0,1) to v2=(1,1) = (1, 0) = 0 deg (BLACK)! -> ALL 3 EDGES BLACK! (BLACK triangle #1!)
    # Check the second pair of triangles & second square!
    #   Consider edge from v2=(1,1) to v0+a0=(1+s3/2, 0.5) [vec (s3/2, -0.5), GREY 150 deg]
    #   and edge from v2=(1,1) to v1+a1=(0.5, 1+s3/2) [vec (-0.5, s3/2), BLACK 120 deg] -> angle between them is 30 deg? No: 150 - 120 = 30 deg? Wait: dot = -s3/4 - s3/4 = -s3/2 = cos(150 deg)!
    #   Aha! Between 30 deg and 120 deg is 90 deg! Look at v0+a0 = (1+s3/2, 0.5) and v1+a1 = (0.5, 1+s3/2):
    #   Check v0+a0+a1 = (0.5+s3/2, 1.5+s3/2)!
    #   Check v3+a0 = (1+s3/2, 1.5)!
    #   Vector from v2=(1,1) to v3+a0=(1+s3/2, 1.5) is (s3/2, 0.5) [30 deg, length 1, GREY]!
    #   Vector from v1+a1=(0.5, 1+s3/2) to v3+a0=(1+s3/2, 1.5) is (0.5+s3/2, 0.5-s3/2) -> wait, length^2 = (0.5+s3/2)^2 + (0.5-s3/2)^2 = 2 -> diagonal of square 2!
    #   YES!! Square 2 has corners:
    #     A = v2 = (1, 1)
    #     B = v3 + a0 = (1 + s3/2, 1.5)         [B - A = (s3/2, 0.5), 30 deg, GREY]
    #     C = v0 + a0 + a1 = (0.5 + s3/2, 1.5 + s3/2)  [C - B = (-0.5, s3/2), 120 deg, BLACK]
    #     D = v1 + a1 = (0.5, 1 + s3/2)         [D - A = (-0.5, s3/2), 120 deg, BLACK; C - D = (s3/2, 0.5), 30 deg, GREY]
    #   CHECK ALL 4 SIDES OF SQUARE 2: EXACT UNIT LENGTH 1.0, EXACT 90-DEGREE ANGLES, ALTERNATING GREY/BLACK!!
    #   CHECK THE REMAINING TWO TRIANGLES:
    #     Triangle 3 (between Square 1's right edge & Square 2's bottom edge?):
    #       v2=(1,1), v0+a0=(1+s3/2, 0.5), v3+a0=(1+s3/2, 1.5)!
    #       Sides: (s3/2,-0.5) [len 1, GREY], (0, 1) [len 1, GREY], (-s3/2, -0.5) [len 1, GREY]! -> GREY TRIANGLE #2!!
    #     Triangle 4 (between Square 2's top-left & shifted Square 1):
    #       v1+a1=(0.5, 1+s3/2), v0+a0+a1=(0.5+s3/2, 1.5+s3/2), v0+a1=(-0.5, 1+s3/2)? Check:
    #       Wait: check total area of 2 squares + 4 equilateral triangles:
    #         2 * 1 + 4 * (sqrt(3)/4) = 2 + sqrt(3) == det(P2d) = (1+s3/2)^2 + 1/4 = 2 + sqrt(3)!! EXACT!!
    #       Find Triangle 4 (BLACK, edge of Square 2 C-D? No, edge B-C = (-0.5, s3/2) BLACK and edge of shifted Square 1!):
    #         v1 + a1 = (0.5, 1 + s3/2), v0 + a1 = (-0.5, 1 + s3/2) [vec (-1,0) BLACK],
    #         wait: v3=(0,1) to v0+a1=(-0.5, 1+s3/2) is (-0.5, s3/2) [120 deg, BLACK]!
    #         YES!! Triangle 4 = (v3, (0,0)), (v1, (0,1)), (v0, (0,1)) -> ALL 3 EDGES BLACK (length 1)!!
    edges = [
        # Square 1 (4 edges)
        (0, 1, (0, 0)),  # (1,0) BLACK
        (1, 2, (0, 0)),  # (0,1) GREY
        (2, 3, (0, 0)),  # (-1,0) BLACK
        (3, 0, (0, 0)),  # (0,-1) GREY
        # Remaining 6 unique edges (total 10 edges for 4 vertices, 6 faces: V - E + F = 4 - 10 + 6 = 0 on torus!)
        (1, 0, (1, 0)),  # v1 -> v0+a0 = (s3/2, 0.5) GREY
        (2, 0, (1, 0)),  # v2 -> v0+a0 = (s3/2, -0.5) GREY
        (2, 3, (1, 0)),  # v2 -> v3+a0 = (s3/2, 0.5) GREY (also edge AB of Square 2)
        (2, 1, (0, 1)),  # v2 -> v1+a1 = (-0.5, s3/2) BLACK (also edge AD of Square 2)
        (3, 1, (0, 1)),  # v3 -> v1+a1 = (0.5, s3/2) BLACK
        (3, 0, (0, 1)),  # v3 -> v0+a1 = (-0.5, s3/2) BLACK (also edge BC of Square 2 shifted by -a0!)
    ]
    squares = [
        [(0, (0, 0)), (1, (0, 0)), (2, (0, 0)), (3, (0, 0))],
        [(2, (0, 0)), (3, (1, 0)), (0, (1, 1)), (1, (0, 1))],
    ]
    triangles = [
        [(1, (0, 0)), (0, (1, 0)), (2, (0, 0))],       # GREY 1
        [(2, (0, 0)), (0, (1, 0)), (3, (1, 0))],       # GREY 2
        [(3, (0, 0)), (2, (0, 0)), (1, (0, 1))],       # BLACK 1
        [(3, (0, 0)), (1, (0, 1)), (0, (0, 1))],       # BLACK 2
    ]
    # Note: ideal side length is L = sqrt(2 + sqrt(3)) = 1.93185165, so c_height = 1.0 corresponds to c/a = 1 / L = 0.517638.
    # If c_over_a is specified (e.g. Reddy alloy XRD a:c = 1.90 -> c/a = 1/1.90), set c_height = c_over_a * L!
    L = math.sqrt(2.0 + math.sqrt(3.0))
    c_h = 1.0 if c_over_a is None else c_over_a * L
    return decorate_square_triangle_tiling(P2d, verts2d, edges, triangles, squares, c_height=c_h, sq_disp=sq_disp)


def build_c15_phase() -> tuple[np.ndarray, np.ndarray]:
    """Cubic Laves C15 (Fd-3m, MgCu2, N=24: 8 Z16 + 16 Z12)."""
    fcc = np.array([[0.0, 0.0, 0.0], [0.0, 0.5, 0.5], [0.5, 0.0, 0.5], [0.5, 0.5, 0.0]])
    basis_8a = np.array([[0.0, 0.0, 0.0], [0.25, 0.25, 0.25]])
    basis_16d = np.array(
        [
            [0.625, 0.625, 0.625],
            [0.625, 0.875, 0.875],
            [0.875, 0.625, 0.875],
            [0.875, 0.875, 0.625],
        ]
    )
    pts = []
    for sh in fcc:
        for b in basis_8a:
            pts.append(np.mod(b + sh, 1.0))
        for b in basis_16d:
            pts.append(np.mod(b + sh, 1.0))
    frac = np.array(pts, dtype=np.float64)
    L = 24.0 ** (1.0 / 3.0)
    return frac, np.eye(3) * L


def build_c14_phase(c_over_a: float = 1.632993161855452, z_4f: float = 1.0 / 16.0, x_6h: float = 5.0 / 6.0) -> tuple[np.ndarray, np.ndarray]:
    """Hexagonal Laves C14 (P6_3/mmc, MgZn2, N=12: 4 Z16 + 8 Z12)."""
    # Hexagonal lattice vectors: a0 = (1, 0, 0), a1 = (-1/2, sqrt(3)/2, 0), a2 = (0, 0, c/a)
    P = np.array(
        [
            [1.0, 0.0, 0.0],
            [-0.5, math.sqrt(3.0) / 2.0, 0.0],
            [0.0, 0.0, c_over_a],
        ],
        dtype=np.float64,
    )
    # Wyckoff 2a (Z12): (0,0,0), (0,0,1/2)
    # Wyckoff 4f (Z16): (1/3,2/3,z), (2/3,1/3,1/2+z), (2/3,1/3,-z), (1/3,2/3,1/2-z)
    # Wyckoff 6h (Z12): (x,2x,1/4), (-2x,-x,1/4), (x,-x,1/4), (-x,-2x,3/4), (2x,x,3/4), (-x,x,3/4)
    x = x_6h
    z = z_4f
    frac = np.mod(
        np.array(
            [
                [0.0, 0.0, 0.0],
                [0.0, 0.0, 0.5],
                [1.0 / 3.0, 2.0 / 3.0, z],
                [2.0 / 3.0, 1.0 / 3.0, 0.5 + z],
                [2.0 / 3.0, 1.0 / 3.0, -z],
                [1.0 / 3.0, 2.0 / 3.0, 0.5 - z],
                [x, 2.0 * x, 0.25],
                [-2.0 * x, -x, 0.25],
                [x, -x, 0.25],
                [-x, -2.0 * x, 0.75],
                [2.0 * x, x, 0.75],
                [-x, x, 0.75],
            ],
            dtype=np.float64,
        ),
        1.0,
    )
    scale = (12.0 / abs(float(np.linalg.det(P)))) ** (1.0 / 3.0)
    return frac, P * scale


def build_a15_sheared(eps_tet: float = 0.0, gamma_xy: float = 0.0) -> tuple[np.ndarray, np.ndarray]:
    """A15 with volume-preserving tetragonal stretch eps_tet and shear gamma_xy."""
    u_a15 = np.array(
        [
            [0.0, 0.0, 0.0],
            [0.5, 0.5, 0.5],
            [0.25, 0.0, 0.5],
            [0.75, 0.0, 0.5],
            [0.0, 0.5, 0.25],
            [0.0, 0.5, 0.75],
            [0.5, 0.25, 0.0],
            [0.5, 0.75, 0.0],
        ]
    )
    S = np.array(
        [
            [math.exp(eps_tet), gamma_xy, 0.0],
            [0.0, math.exp(eps_tet), 0.0],
            [0.0, 0.0, math.exp(-2.0 * eps_tet)],
        ],
        dtype=np.float64,
    )
    P = 2.0 * S
    return u_a15, P


def evaluate_candidate(
    sid: str,
    name: str,
    frac: np.ndarray,
    P: np.ndarray,
    refine_levels: int = 2,
    lagrange_order: int = 3,
    save_artifacts: bool = True,
) -> dict:
    """Solve equal-volume Laguerre, export .fe, relax in SE (M1 + high-quad Lagrange), verify geometry."""
    t0 = time.time()
    d_vor = compute_power_diagram(frac, P)
    vor_vols = d_vor["volumes"]
    vor_vol_std = float(np.std(vor_vols) / np.mean(vor_vols))

    d_eq = solve_equal_volume_laguerre(frac, P)
    if not d_eq["converged"]:
        raise RuntimeError(f"Laguerre Newton failed to converge on {sid}: max_vol_rel_err={d_eq['max_vol_rel_err']}")

    fe_path = CAND_STRUCT_DIR / f"{sid}.fe"
    fe_info = export_to_fe(d_eq, fe_path, title=f"Spec S2: {name}")

    dmp_path = CAND_STRUCT_DIR / "dumps" / f"{sid}_M1_r{refine_levels}.dmp"
    se_res = relax_fe_in_evolver(
        fe_path,
        n_cells=len(frac),
        v_torus=abs(float(np.linalg.det(P))),
        refine_levels=refine_levels,
        lagrange_order=lagrange_order,
        dump_path=dmp_path,
        timeout_sec=600,
    )

    cells_json = (CAND_STRUCT_DIR / f"{sid}_cells.json") if save_artifacts else None
    geom_report = unwrap_and_verify(dmp_path, export_cells_json=cells_json)
    geom_json_path = RESULTS_DIR / f"S2_{sid}_geom_audit.json"
    geom_json_path.write_text(json.dumps(geom_report, indent=2))

    # Build Z_p histogram
    zp_hist = {}
    for fcnt in fe_info["cell_face_counts"]:
        zp_hist[f"Z{fcnt}"] = zp_hist.get(f"Z{fcnt}", 0) + 1

    s_best = se_res["lagrange"]["S_cell"] if se_res["lagrange"] else se_res["best_m1_S_cell"]
    delta_relax = d_eq["S_cell"] - s_best

    rec = {
        "id": sid,
        "name": name,
        "n_cells": len(frac),
        "periods": P.tolist(),
        "voronoi_unequal": {
            "S_cell": d_vor["S_cell"],
            "A_sphere": d_vor["A_sphere"],
            "vol_min": float(vor_vols.min()),
            "vol_max": float(vor_vols.max()),
            "vol_cv": vor_vol_std,
        },
        "laguerre_equal_vol": {
            "S_cell": d_eq["S_cell"],
            "A_sphere": d_eq["A_sphere"],
            "newton_iters": d_eq["newton_iters"],
            "max_vol_rel_err": d_eq["max_vol_rel_err"],
        },
        "topology": {
            "mean_faces": fe_info["mean_faces"],
            "F_rms": fe_info["F_rms"],
            "zp_hist": zp_hist,
            "face_gon_hist": fe_info["face_gon_hist"],
            "x_15": zp_hist.get("Z15", 0) / len(frac),
            "x_16": zp_hist.get("Z16", 0) / len(frac),
        },
        "evolver": se_res,
        "delta_relax": delta_relax,
        "S_cell_continuum_est": s_best,
        "S_cell_pl_upper_bound": se_res["best_m1_S_cell"],
        "A_sphere_est": s_best / SPHERE_AREA,
        "Q_iso_est": (36.0 * math.pi) / (s_best ** 3),
        "geom_all_ok": all(v for v in geom_report["checks"].values() if isinstance(v, bool)),
        "geom_checks": geom_report["checks"],
        "fe_file": str(fe_path.relative_to(ROOT)),
        "mesh_cells_json": str(cells_json.relative_to(ROOT)) if cells_json else None,
        "geom_audit_json": str(geom_json_path.relative_to(ROOT)),
        "runtime_sec": round(time.time() - t0, 2),
    }
    print(
        f"[{sid}] N={len(frac)} Z={zp_hist} | S_Lag={d_eq['S_cell']:.6f} | "
        f"M1_r{refine_levels}={se_res['best_m1_S_cell']:.6f} | "
        f"Lag_p{lagrange_order}={s_best:.7f} (A={s_best/SPHERE_AREA:.6f}, qdiff={se_res['lagrange']['quad_diff']:.1e}) | "
        f"dRelax={delta_relax:.6f} | geom_ok={rec['geom_all_ok']} ({rec['runtime_sec']}s)"
    )
    return rec


def optimize_metric_laguerre(builder_fn, init_params: list[float], bounds: list[tuple[float, float]], label: str) -> tuple[list[float], float]:
    """Optimize metric parameters on exact equal-volume Laguerre area S_Lag."""
    best = {"p": list(init_params), "s": 1e9}

    def obj(x):
        for xi, (lo, hi) in zip(x, bounds):
            if xi < lo or xi > hi:
                return 10.0 + abs(xi - lo) + abs(xi - hi)
        try:
            frac, P = builder_fn(*x)
            d = solve_equal_volume_laguerre(frac, P, tol=1e-11, max_iter=30)
            if not d["converged"]:
                return 10.0
            if d["S_cell"] < best["s"]:
                best["s"] = d["S_cell"]
                best["p"] = [float(v) for v in x]
            return d["S_cell"]
        except Exception:
            return 10.0

    minimize(obj, init_params, method="Nelder-Mead", options={"xatol": 1e-4, "fatol": 1e-8, "maxiter": 120})
    print(f"  Metric opt [{label}]: init={init_params} -> opt={[round(v, 5) for v in best['p']]} | S_Lag={best['s']:.9f}")
    return best["p"], best["s"]


def main():
    CAND_STRUCT_DIR.mkdir(parents=True, exist_ok=True)
    CAND_RES_DIR.mkdir(parents=True, exist_ok=True)

    results = {
        "spec_id": "S2",
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wp_locked_continuum": 5.288338993,
        "wp_record_pl_threshold": 5.28833898,
        "kelvin_locked_continuum": 5.306276020,
        "a15_shear_check": [],
        "fk_h2_audit": [],
        "skt_h5_intergrowths": [],
    }

    # --- PART 1: A15 Shear & Tetragonal Stability Check (H2) ---
    print("\n=== Part 1: A15 Metric Shear/Stretch Stability Check ===")
    for eps, gam in [(0.0, 0.0), (0.02, 0.0), (-0.02, 0.0), (0.0, 0.03), (0.015, 0.02)]:
        frac, P = build_a15_sheared(eps, gam)
        d_eq = solve_equal_volume_laguerre(frac, P)
        fe_tmp = CAND_STRUCT_DIR / f"_tmp_a15_e{eps}_g{gam}.fe"
        export_to_fe(d_eq, fe_tmp, "A15 shear test")
        se = relax_fe_in_evolver(fe_tmp, 8, 8.0, refine_levels=2, lagrange_order=3)
        fe_tmp.unlink(missing_ok=True)
        row = {
            "eps_tet": eps,
            "gamma_xy": gam,
            "S_Lag": d_eq["S_cell"],
            "S_M1_r2": se["best_m1_S_cell"],
            "S_Lag_p3": se["lagrange"]["S_cell"],
            "delta_vs_cubic": se["lagrange"]["S_cell"] - 5.288338993,
        }
        results["a15_shear_check"].append(row)
        print(f"  A15 (eps={eps:+.3f}, gam={gam:+.3f}): S_Lag={row['S_Lag']:.9f} | SE_p3={row['S_Lag_p3']:.9f} (dWP={row['delta_vs_cubic']:+.2e})")

    # --- PART 2: H2 Metric-Locking & Reddy Footnote 7 Audit (sigma, H, Z, C14, C15) ---
    print("\n=== Part 2: H2 Frank-Kasper Audit (Alloy-XRD vs Unlocked Metric) ===")

    # 2a. Sigma (N=30): alloy XRD (a/c = 1.90 -> c/a = 1/1.90) vs metric-optimized (c/a, sq_disp)
    frac_sig_xrd, P_sig_xrd = build_sigma_phase(c_over_a=1.0 / 1.90, sq_disp=0.25)
    results["fk_h2_audit"].append(evaluate_candidate("fk_sigma_xrd", "FK sigma (alloy XRD a/c=1.90)", frac_sig_xrd, P_sig_xrd, refine_levels=2, lagrange_order=3))
    opt_sig, _ = optimize_metric_laguerre(lambda ca, sd: build_sigma_phase(c_over_a=ca, sq_disp=sd), [1.0 / 1.93185, 0.25], [(0.35, 0.75), (0.18, 0.32)], "sigma")
    frac_sig_opt, P_sig_opt = build_sigma_phase(c_over_a=opt_sig[0], sq_disp=opt_sig[1])
    rec_sig_opt = evaluate_candidate("fk_sigma_opt", "FK sigma (metric-unlocked)", frac_sig_opt, P_sig_opt, refine_levels=2, lagrange_order=3)
    rec_sig_opt["opt_params"] = {"c_over_a": opt_sig[0], "a_over_c": 1.0 / opt_sig[0], "sq_disp": opt_sig[1]}
    results["fk_h2_audit"].append(rec_sig_opt)

    # 2b. H phase (st, N=15 primitive): alloy XRD (Reddy Fig. 9 a:b:c = 1:3.88:1 -> y_total=1.94) vs unlocked (c, tri_y, sq_y, sq_disp)
    scale_h_xrd = 1.94 / (1.0 + math.sqrt(3.0) / 2.0)
    frac_h_xrd, P_h_xrd = build_skt_intergrowth(1, c_height=1.0, tri_y_scale=scale_h_xrd, sq_y_scale=scale_h_xrd, sq_disp=0.25)
    results["fk_h2_audit"].append(evaluate_candidate("fk_H_xrd", "FK H (alloy XRD a:b:c=1:3.88:1)", frac_h_xrd, P_h_xrd, refine_levels=2, lagrange_order=3))
    opt_h, _ = optimize_metric_laguerre(
        lambda c, ty, sy, sd: build_skt_intergrowth(1, c_height=c, tri_y_scale=ty, sq_y_scale=sy, sq_disp=sd),
        [1.0, 1.0, 1.0, 0.25],
        [(0.7, 1.4), (0.7, 1.4), (0.7, 1.4), (0.18, 0.32)],
        "H (st)",
    )
    frac_h_opt, P_h_opt = build_skt_intergrowth(1, c_height=opt_h[0], tri_y_scale=opt_h[1], sq_y_scale=opt_h[2], sq_disp=opt_h[3])
    rec_h_opt = evaluate_candidate("fk_H_opt", "FK H (metric-unlocked)", frac_h_opt, P_h_opt, refine_levels=2, lagrange_order=3)
    rec_h_opt["opt_params"] = {"c": opt_h[0], "tri_y": opt_h[1], "sq_y": opt_h[2], "sq_disp": opt_h[3]}
    results["fk_h2_audit"].append(rec_h_opt)

    # 2c. Z phase (t, N=7): alloy XRD (c/a = 0.993) vs metric-unlocked (c, tri_y)
    frac_z_xrd, P_z_xrd = build_skt_intergrowth(0, c_height=0.993, tri_y_scale=1.0)
    results["fk_h2_audit"].append(evaluate_candidate("fk_Z_xrd", "FK Z (alloy XRD c/a=0.993)", frac_z_xrd, P_z_xrd, refine_levels=2, lagrange_order=3))
    opt_z, _ = optimize_metric_laguerre(
        lambda c, ty: build_skt_intergrowth(0, c_height=c, tri_y_scale=ty),
        [1.0, 1.0],
        [(0.6, 1.5), (0.7, 1.4)],
        "Z (t)",
    )
    frac_z_opt, P_z_opt = build_skt_intergrowth(0, c_height=opt_z[0], tri_y_scale=opt_z[1])
    rec_z_opt = evaluate_candidate("fk_Z_opt", "FK Z (metric-unlocked)", frac_z_opt, P_z_opt, refine_levels=2, lagrange_order=3)
    rec_z_opt["opt_params"] = {"c": opt_z[0], "tri_y": opt_z[1]}
    results["fk_h2_audit"].append(rec_z_opt)

    # 2d. C14 (N=12) & C15 (N=24)
    frac_c14_xrd, P_c14_xrd = build_c14_phase(c_over_a=1.63)
    results["fk_h2_audit"].append(evaluate_candidate("fk_C14_xrd", "FK C14 (alloy XRD c/a=1.63)", frac_c14_xrd, P_c14_xrd, refine_levels=2, lagrange_order=3))
    opt_c14, _ = optimize_metric_laguerre(
        lambda ca, z4, x6: build_c14_phase(c_over_a=ca, z_4f=z4, x_6h=x6),
        [1.633, 1.0 / 16.0, 5.0 / 6.0],
        [(1.2, 2.2), (0.02, 0.12), (0.75, 0.92)],
        "C14",
    )
    frac_c14_opt, P_c14_opt = build_c14_phase(c_over_a=opt_c14[0], z_4f=opt_c14[1], x_6h=opt_c14[2])
    rec_c14_opt = evaluate_candidate("fk_C14_opt", "FK C14 (metric-unlocked)", frac_c14_opt, P_c14_opt, refine_levels=2, lagrange_order=3)
    rec_c14_opt["opt_params"] = {"c_over_a": opt_c14[0], "z_4f": opt_c14[1], "x_6h": opt_c14[2]}
    results["fk_h2_audit"].append(rec_c14_opt)

    frac_c15, P_c15 = build_c15_phase()
    results["fk_h2_audit"].append(evaluate_candidate("fk_C15_cubic", "FK C15 (cubic)", frac_c15, P_c15, refine_levels=2, lagrange_order=3))

    # --- PART 3: H5 Sadoc-Mosseri Dilute-Z15 Periodic Intergrowth Series s^k t (k = 0..4) ---
    print("\n=== Part 3: H5 Sadoc-Mosseri Dilute-Z15 Periodic Intergrowth Series s^k t ===")
    # Include k=0 (Z_opt) and k=1 (H_opt) already computed, plus novel k=2 (N=23), k=3 (N=31), k=4 (N=39)
    results["skt_h5_intergrowths"].append({"k_squares": 0, **rec_z_opt})
    results["skt_h5_intergrowths"].append({"k_squares": 1, **rec_h_opt})

    for k in [2, 3, 4]:
        opt_k, _ = optimize_metric_laguerre(
            lambda c, ty, sy, sd, kk=k: build_skt_intergrowth(kk, c_height=c, tri_y_scale=ty, sq_y_scale=sy, sq_disp=sd),
            [1.0, 1.0, 1.0, 0.25],
            [(0.7, 1.4), (0.7, 1.4), (0.7, 1.4), (0.18, 0.32)],
            f"s{k}t (N={8*k+7})",
        )
        frac_k, P_k = build_skt_intergrowth(k, c_height=opt_k[0], tri_y_scale=opt_k[1], sq_y_scale=opt_k[2], sq_disp=opt_k[3])
        rec_k = evaluate_candidate(
            f"skt_s{k}t",
            f"Sadoc-Mosseri s^{k}t Intergrowth (N={8*k+7})",
            frac_k,
            P_k,
            refine_levels=2,
            lagrange_order=3,
        )
        rec_k["k_squares"] = k
        rec_k["opt_params"] = {"c": opt_k[0], "tri_y": opt_k[1], "sq_y": opt_k[2], "sq_disp": opt_k[3]}
        results["skt_h5_intergrowths"].append(rec_k)

    # Compute exact finite-difference defect insertion slope (S(x15) - S_WP) / x15
    s_wp = 5.288338993
    print("\n=== H5 Defect Insertion Slope Summary (x_15 -> 0+) ===")
    slopes = []
    for rec in results["skt_h5_intergrowths"]:
        x15 = rec["topology"]["x_15"]
        s_val = rec["S_cell_continuum_est"]
        excess = s_val - s_wp
        slope = excess / x15
        slopes.append({"id": rec["id"], "k": rec["k_squares"], "N": rec["n_cells"], "x_15": x15, "S_cell": s_val, "excess_over_wp": excess, "slope_dS_dx15": slope})
        print(f"  k={rec['k_squares']} ({rec['id']:8s}, N={rec['n_cells']:2d}, x15={x15:.5f}): S={s_val:.7f} | S-WP={excess:+.7f} | (S-WP)/x15={slope:+.6f}")
    results["h5_slope_analysis"] = slopes

    # Export dashboard candidate summaries for key Kelvin-beating / audited phases
    dashboard_candidates = [rec_sig_opt, rec_h_opt] + [r for r in results["skt_h5_intergrowths"] if r["k_squares"] >= 2]
    for r in dashboard_candidates:
        cand_meta = {
            "id": r["id"],
            "name": r["name"],
            "family": "Frank-Kasper / Sadoc-Mosseri",
            "category": "candidate",
            "space_group": "P4_2/mnm" if "sigma" in r["id"] else "Cmmm / Monoclinic",
            "n_cells": r["n_cells"],
            "S_cell": r["S_cell_continuum_est"],
            "S_cell_linear_ub": r["S_cell_pl_upper_bound"],
            "A_sphere": r["A_sphere_est"],
            "Q_iso": r["Q_iso_est"],
            "mean_faces": r["topology"]["mean_faces"],
            "cell_types_summary": ", ".join(f"{v} × {k}" for k, v in sorted(r["topology"]["zp_hist"].items())),
            "opus_verified": False,
            "verification_doc": None,
            "mesh_cells_json": r["mesh_cells_json"],
            "geom_audit_json": r["geom_audit_json"],
            "convergence_m1": r["evolver"]["m1_levels"],
            "notes": f"Spec S2 metric-unlocked candidate; S_Lag={r['laguerre_equal_vol']['S_cell']:.6f}, dRelax={r['delta_relax']:.6f}, geom_ok={r['geom_all_ok']}.",
        }
        (CAND_RES_DIR / f"{r['id']}.json").write_text(json.dumps(cand_meta, indent=2))

    out_json = RESULTS_DIR / "S2_fk_intergrowths_results.json"
    out_json.write_text(json.dumps(results, indent=2))
    print(f"\nWrote full Spec S2 results to {out_json}")


if __name__ == "__main__":
    main()
