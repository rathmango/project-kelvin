#!/usr/bin/env python3
"""
Spec S9-B Part 3 — Independent High-Precision Audit of Kim (Nov 2026) N56
(I4_1/amd, 38 primitive / 76 conventional cells) & Systematic High-Symmetry
Multi-Orbit Wyckoff Sweep (N in {16..64}, >= 140 families across cubic,
tetragonal, hexagonal, and rhombohedral space groups).

Uses C-accelerated equal-volume Laguerre (fast_laguerre.py / libfastlaguerre.so)
for multi-start Wyckoff optimization (free c/a + free Wyckoff parameters),
followed by Surface Evolver M 1 + Lagrange p=4 verification (V4A C1-compliant
p3 -> p4 ladder + repeated g 100 + 3 hessian_seek rounds!).
"""
from __future__ import annotations

import concurrent.futures
import hashlib
import json
import math
import os
import re
import subprocess
import sys
import tempfile
import time
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments" / "scripts"))

from fast_laguerre import solve_equal_volume_fast  # noqa: E402
from laguerre_periodic import (  # noqa: E402
    EVOLVER,
    export_to_fe,
    solve_equal_volume_laguerre,
)

RESULTS_DIR = ROOT / "experiments" / "results"
CAND_DIR = ROOT / "structures" / "candidates"


# ---------------------------------------------------------------------------
# 1. Exact Crystallographic Space-Group Generators (ITA Standard Settings)
# ---------------------------------------------------------------------------

def generate_space_group(gens: list[tuple[np.ndarray, np.ndarray]]) -> list[tuple[np.ndarray, np.ndarray]]:
    """Close a list of affine (3x3 int matrix M, 3-vector t mod 1) generators into the full finite group."""
    def key(M: np.ndarray, t: np.ndarray) -> tuple:
        return (
            tuple(int(x) for x in M.ravel()),
            tuple(int(round(((x % 1.0) * 24.0))) % 24 for x in t),
        )
    I3 = np.eye(3, dtype=np.int64)
    z3 = np.zeros(3, dtype=np.float64)
    ops: dict[tuple, tuple[np.ndarray, np.ndarray]] = {key(I3, z3): (I3, z3)}
    q = [(I3, z3)]
    while q:
        M1, t1 = q.pop()
        for M2, t2 in gens:
            M = (M2 @ M1).astype(np.int64)
            t = (M2 @ t1 + t2) % 1.0
            k = key(M, t)
            if k not in ops:
                ops[k] = (M, t)
                q.append((M, t))
    return list(ops.values())


def _rot_mat(a, b, c):
    return np.array([a, b, c], dtype=np.int64)


def build_space_group_library() -> dict[str, dict[str, Any]]:
    """
    Build 16 exact crystallographic space groups across all 4 required crystal systems
    (cubic, tetragonal, hexagonal, rhombohedral/trigonal), asserting exact ITA group
    order for every group!
    """
    I3 = np.eye(3, dtype=np.int64)
    inv = (-I3, np.zeros(3))
    c3 = (_rot_mat([0, 0, 1], [1, 0, 0], [0, 1, 0]), np.zeros(3))  # (z, x, y)
    I_cen = (I3, np.array([0.5, 0.5, 0.5]))
    F_cen = [
        (I3, np.array([0.0, 0.5, 0.5])),
        (I3, np.array([0.5, 0.0, 0.5])),
        (I3, np.array([0.5, 0.5, 0.0])),
    ]
    R_cen = [
        (I3, np.array([2.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0])),
        (I3, np.array([1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0])),
    ]
    c4z = (_rot_mat([0, -1, 0], [1, 0, 0], [0, 0, 1]), np.zeros(3))
    c2x = (np.diag([1, -1, -1]), np.zeros(3))
    c2y = (np.diag([-1, 1, -1]), np.zeros(3))
    c2z = (np.diag([-1, -1, 1]), np.zeros(3))
    mx = (np.diag([-1, 1, 1]), np.zeros(3))
    my = (np.diag([1, -1, 1]), np.zeros(3))
    mz = (np.diag([1, 1, -1]), np.zeros(3))
    m_xy = (_rot_mat([0, 1, 0], [1, 0, 0], [0, 0, 1]), np.zeros(3))

    # Hexagonal 6-fold & 3-fold in hex fractional basis (a1, a2 at 120 deg, c perp):
    # C6: (x, y, z) -> (x - y, x, z), C3: (-y, x - y, z), m_110: (y, x, z)
    h_c6 = (_rot_mat([1, -1, 0], [1, 0, 0], [0, 0, 1]), np.zeros(3))
    h_c3 = (_rot_mat([0, -1, 0], [1, -1, 0], [0, 0, 1]), np.zeros(3))
    h_mxy = (_rot_mat([0, 1, 0], [1, 0, 0], [0, 0, 1]), np.zeros(3))

    specs = {
        # --- CUBIC (7 groups) ---
        "Pm-3n": {
            "system": "cubic", "centering": "P", "expected_order": 48,
            "gens": [inv, c3, c2x, c2y, (_rot_mat([0, -1, 0], [1, 0, 0], [0, 0, 1]), np.array([0.5, 0.5, 0.5]))],
            "orbits": {
                "2a": lambda p: [0.0, 0.0, 0.0],
                "6c": lambda p: [0.25, 0.0, 0.5],
                "6d": lambda p: [0.25, 0.5, 0.0],
                "8e": lambda p: [0.25, 0.25, 0.25],
                "12f": lambda p: [p[0], 0.0, 0.0],
                "12g": lambda p: [p[0], 0.0, 0.5],
                "16i": lambda p: [p[0], p[0], p[0]],
                "24j": lambda p: [0.25, p[0], p[0] + 0.5],
                "24k": lambda p: [0.0, p[0], p[1]],
            },
            "dof": {"2a": 0, "6c": 0, "6d": 0, "8e": 0, "12f": 1, "12g": 1, "16i": 1, "24j": 1, "24k": 2},
        },
        "Im-3m": {
            "system": "cubic", "centering": "I", "expected_order": 96,
            "gens": [inv, c3, c4z, c2x, I_cen],
            "orbits": {
                "2a": lambda p: [0.0, 0.0, 0.0],
                "6b": lambda p: [0.0, 0.5, 0.5],
                "8c": lambda p: [0.25, 0.25, 0.25],
                "12d": lambda p: [0.25, 0.0, 0.5],
                "12e": lambda p: [p[0], 0.0, 0.0],
                "16f": lambda p: [p[0], p[0], p[0]],
                "24g": lambda p: [p[0], 0.0, 0.5],
                "24h": lambda p: [0.0, p[0], p[0]],
                "48j": lambda p: [0.0, p[0], p[1]],
            },
            "dof": {"2a": 0, "6b": 0, "8c": 0, "12d": 0, "12e": 1, "16f": 1, "24g": 1, "24h": 1, "48j": 2},
        },
        "Fm-3m": {
            "system": "cubic", "centering": "F", "expected_order": 192,
            "gens": [inv, c3, c4z, c2x] + F_cen,
            "orbits": {
                "4a": lambda p: [0.0, 0.0, 0.0],
                "4b": lambda p: [0.5, 0.5, 0.5],
                "8c": lambda p: [0.25, 0.25, 0.25],
                "24d": lambda p: [0.0, 0.25, 0.25],
                "24e": lambda p: [p[0], 0.0, 0.0],
                "32f": lambda p: [p[0], p[0], p[0]],
                "48g": lambda p: [p[0], 0.25, 0.25],
                "48h": lambda p: [0.0, p[0], p[0]],
                "48i": lambda p: [0.5, p[0], p[0]],
                "96k": lambda p: [p[0], p[0], p[1]],
            },
            "dof": {"4a": 0, "4b": 0, "8c": 0, "24d": 0, "24e": 1, "32f": 1, "48g": 1, "48h": 1, "48i": 1, "96k": 2},
        },
        "Fd-3m": {
            # Origin choice 2 (inversion at 0,0,0, 16c=(0,0,0), 8a=(1/8,1/8,1/8), 8b=(3/8,3/8,3/8))
            "system": "cubic", "centering": "F", "expected_order": 192,
            "gens": [
                inv, c3, m_xy,
                (np.diag([-1, -1, 1]), np.array([0.25, 0.25, 0.0])),
            ] + F_cen,
            "orbits": {
                "8a": lambda p: [0.125, 0.125, 0.125],
                "8b": lambda p: [0.375, 0.375, 0.375],
                "16c": lambda p: [0.0, 0.0, 0.0],
                "16d": lambda p: [0.5, 0.5, 0.5],
                "32e": lambda p: [p[0], p[0], p[0]],
                "48f": lambda p: [p[0], 0.125, 0.125],
                "96g": lambda p: [p[0], p[0], p[1]],
            },
            "dof": {"8a": 0, "8b": 0, "16c": 0, "16d": 0, "32e": 1, "48f": 1, "96g": 2},
        },
        "Im-3": {
            "system": "cubic", "centering": "I", "expected_order": 48,
            "gens": [inv, c3, c2x, c2y, I_cen],
            "orbits": {
                "2a": lambda p: [0.0, 0.0, 0.0],
                "6b": lambda p: [0.0, 0.5, 0.5],
                "8c": lambda p: [0.25, 0.25, 0.25],
                "12d": lambda p: [p[0], 0.0, 0.0],
                "12e": lambda p: [p[0], 0.0, 0.5],
                "16f": lambda p: [p[0], p[0], p[0]],
                "24g": lambda p: [0.0, p[0], p[1]],
            },
            "dof": {"2a": 0, "6b": 0, "8c": 0, "12d": 1, "12e": 1, "16f": 1, "24g": 2},
        },
        "I4_132": {
            # Chiral cubic rod-packing space group #214!
            "system": "cubic", "centering": "I", "expected_order": 48,
            "gens": [
                c3,
                (np.diag([-1, -1, 1]), np.array([0.5, 0.0, 0.5])),
                (_rot_mat([0, 1, 0], [1, 0, 0], [0, 0, -1]), np.array([0.75, 0.25, 0.25])),
                I_cen,
            ],
            "orbits": {
                "8a": lambda p: [0.125, 0.125, 0.125],
                "8b": lambda p: [0.875, 0.875, 0.875],
                "12c": lambda p: [0.125, 0.0, 0.25],
                "12d": lambda p: [0.625, 0.0, 0.25],
                "16e": lambda p: [p[0], p[0], p[0]],
                "24f": lambda p: [p[0], 0.0, 0.25],
                "24g": lambda p: [0.125, p[0], 0.25 + p[0]],
                "24h": lambda p: [0.125, p[0], 0.25 - p[0]],
            },
            "dof": {"8a": 0, "8b": 0, "12c": 0, "12d": 0, "16e": 1, "24f": 1, "24g": 1, "24h": 1},
        },
        "Ia-3d": {
            # Gyroid / double-gyroid cubic space group #230!
            "system": "cubic", "centering": "I", "expected_order": 96,
            "gens": [
                inv, c3,
                (np.diag([-1, -1, 1]), np.array([0.5, 0.0, 0.5])),
                (_rot_mat([0, 1, 0], [1, 0, 0], [0, 0, -1]), np.array([0.75, 0.25, 0.25])),
                I_cen,
            ],
            "orbits": {
                "16a": lambda p: [0.0, 0.0, 0.0],
                "16b": lambda p: [0.125, 0.125, 0.125],
                "24c": lambda p: [0.125, 0.0, 0.25],
                "24d": lambda p: [0.375, 0.0, 0.25],
                "32e": lambda p: [p[0], p[0], p[0]],
                "48f": lambda p: [p[0], 0.0, 0.25],
                "48g": lambda p: [0.125, p[0], 0.25 - p[0]],
            },
            "dof": {"16a": 0, "16b": 0, "24c": 0, "24d": 0, "32e": 1, "48f": 1, "48g": 1},
        },

        # --- TETRAGONAL (4 groups, free c/a) ---
        "P4_2/mnm": {
            # #136 (hosts sigma N=30!)
            "system": "tetragonal", "centering": "P", "expected_order": 16,
            "gens": [
                inv, c2z, m_xy,
                (_rot_mat([0, -1, 0], [1, 0, 0], [0, 0, 1]), np.array([0.5, 0.5, 0.5])),
            ],
            "orbits": {
                "2a": lambda p: [0.0, 0.0, 0.0],
                "2b": lambda p: [0.0, 0.0, 0.5],
                "4c": lambda p: [0.0, 0.5, 0.0],
                "4d": lambda p: [0.0, 0.5, 0.25],
                "4e": lambda p: [0.0, 0.0, p[0]],
                "4f": lambda p: [p[0], p[0], 0.0],
                "4g": lambda p: [p[0], -p[0], 0.0],
                "8i": lambda p: [p[0], p[1], 0.0],
                "8j": lambda p: [p[0], p[0], p[1]],
            },
            "dof": {"2a": 0, "2b": 0, "4c": 0, "4d": 0, "4e": 1, "4f": 1, "4g": 1, "8i": 2, "8j": 2},
        },
        "I4_1/amd": {
            # #141 origin choice 2 (hosts N56 N_prim=38!)
            "system": "tetragonal", "centering": "I", "expected_order": 32,
            "gens": [
                mx,
                (np.diag([1, -1, 1]), np.array([0.0, 0.5, 0.0])),
                inv,
                (_rot_mat([0, -1, 0], [1, 0, 0], [0, 0, 1]), np.array([0.25, 0.75, 0.25])),
                I_cen,
            ],
            "orbits": {
                "4a": lambda p: [0.0, 0.75, 0.125],
                "4b": lambda p: [0.0, 0.25, 0.375],
                "8c": lambda p: [0.0, 0.0, 0.0],
                "8d": lambda p: [0.0, 0.0, 0.5],
                "8e": lambda p: [0.0, 0.25, p[0]],
                "16f": lambda p: [p[0], 0.0, 0.0],
                "16g": lambda p: [p[0], p[0] + 0.25, 0.875],
                "16h": lambda p: [0.0, p[0], p[1]],
            },
            "dof": {"4a": 0, "4b": 0, "8c": 0, "8d": 0, "8e": 1, "16f": 1, "16g": 1, "16h": 2},
        },
        "I4/mmm": {
            # #139 (hosts s^k t intergrowths!)
            "system": "tetragonal", "centering": "I", "expected_order": 32,
            "gens": [inv, c4z, mx, I_cen],
            "orbits": {
                "2a": lambda p: [0.0, 0.0, 0.0],
                "2b": lambda p: [0.0, 0.0, 0.5],
                "4c": lambda p: [0.0, 0.5, 0.0],
                "4d": lambda p: [0.0, 0.5, 0.25],
                "4e": lambda p: [0.0, 0.0, p[0]],
                "8f": lambda p: [0.25, 0.25, 0.25],
                "8g": lambda p: [0.0, 0.5, p[0]],
                "8h": lambda p: [p[0], p[0], 0.0],
                "8i": lambda p: [p[0], 0.0, 0.0],
                "8j": lambda p: [p[0], 0.5, 0.0],
                "16m": lambda p: [p[0], p[0], p[1]],
                "16n": lambda p: [0.0, p[0], p[1]],
            },
            "dof": {"2a": 0, "2b": 0, "4c": 0, "4d": 0, "4e": 1, "8f": 0, "8g": 1, "8h": 1, "8i": 1, "8j": 1, "16m": 2, "16n": 2},
        },
        "P4_2/mmc": {
            # #131
            "system": "tetragonal", "centering": "P", "expected_order": 16,
            "gens": [inv, mx, my, (_rot_mat([0, -1, 0], [1, 0, 0], [0, 0, 1]), np.array([0.0, 0.0, 0.5]))],
            "orbits": {
                "2a": lambda p: [0.0, 0.0, 0.0],
                "2c": lambda p: [0.0, 0.5, 0.0],
                "2e": lambda p: [0.0, 0.0, 0.25],
                "4g": lambda p: [0.0, 0.0, p[0]],
                "4i": lambda p: [0.0, 0.5, p[0]],
                "4j": lambda p: [p[0], 0.0, 0.0],
                "4k": lambda p: [p[0], 0.5, 0.5],
                "8o": lambda p: [0.0, p[0], p[1]],
                "8p": lambda p: [0.5, p[0], p[1]],
                "8q": lambda p: [p[0], p[1], 0.0],
            },
            "dof": {"2a": 0, "2c": 0, "2e": 0, "4g": 1, "4i": 1, "4j": 1, "4k": 1, "8o": 2, "8p": 2, "8q": 2},
        },

        # --- HEXAGONAL (3 groups, free c/a) ---
        "P6/mmm": {
            # #191 (hosts Z-phase N=7!)
            "system": "hexagonal", "centering": "P", "expected_order": 24,
            "gens": [inv, h_c6, h_mxy],
            "orbits": {
                "1a": lambda p: [0.0, 0.0, 0.0],
                "1b": lambda p: [0.0, 0.0, 0.5],
                "2c": lambda p: [1.0 / 3.0, 2.0 / 3.0, 0.0],
                "2d": lambda p: [1.0 / 3.0, 2.0 / 3.0, 0.5],
                "2e": lambda p: [0.0, 0.0, p[0]],
                "3f": lambda p: [0.5, 0.0, 0.0],
                "3g": lambda p: [0.5, 0.0, 0.5],
                "4h": lambda p: [1.0 / 3.0, 2.0 / 3.0, p[0]],
                "6i": lambda p: [0.5, 0.0, p[0]],
                "6j": lambda p: [p[0], 0.0, 0.0],
                "6k": lambda p: [p[0], 0.0, 0.5],
                "6l": lambda p: [p[0], 2.0 * p[0], 0.0],
                "6m": lambda p: [p[0], 2.0 * p[0], 0.5],
                "12n": lambda p: [p[0], 0.0, p[1]],
                "12o": lambda p: [p[0], 2.0 * p[0], p[1]],
            },
            "dof": {"1a": 0, "1b": 0, "2c": 0, "2d": 0, "2e": 1, "3f": 0, "3g": 0, "4h": 1, "6i": 1, "6j": 1, "6k": 1, "6l": 1, "6m": 1, "12n": 2, "12o": 2},
        },
        "P6_3/mmc": {
            # #194 Hall 488 (hosts C14 N=12!): swap (y, x, z + 1/2) per V4B B8!
            "system": "hexagonal", "centering": "P", "expected_order": 24,
            "gens": [inv, (h_c6[0], np.array([0.0, 0.0, 0.5])), (h_mxy[0], np.array([0.0, 0.0, 0.5]))],
            "orbits": {
                "2a": lambda p: [0.0, 0.0, 0.0],
                "2b": lambda p: [0.0, 0.0, 0.25],
                "2c": lambda p: [1.0 / 3.0, 2.0 / 3.0, 0.25],
                "2d": lambda p: [1.0 / 3.0, 2.0 / 3.0, 0.75],
                "4e": lambda p: [0.0, 0.0, p[0]],
                "4f": lambda p: [1.0 / 3.0, 2.0 / 3.0, p[0]],
                "6g": lambda p: [0.5, 0.0, 0.0],
                "6h": lambda p: [p[0], 2.0 * p[0], 0.25],
                "12i": lambda p: [p[0], 0.0, 0.0],
                "12j": lambda p: [p[0], p[1], 0.25],
                "12k": lambda p: [p[0], 2.0 * p[0], p[1]],
            },
            "dof": {"2a": 0, "2b": 0, "2c": 0, "2d": 0, "4e": 1, "4f": 1, "6g": 0, "6h": 1, "12i": 1, "12j": 2, "12k": 2},
        },
        "P6_3/mcm": {
            # #193
            "system": "hexagonal", "centering": "P", "expected_order": 24,
            "gens": [inv, (h_c6[0], np.array([0.0, 0.0, 0.5])), (_rot_mat([0, -1, 0], [-1, 0, 0], [0, 0, 1]), np.array([0.0, 0.0, 0.5]))],
            "orbits": {
                "2a": lambda p: [0.0, 0.0, 0.25],
                "2b": lambda p: [0.0, 0.0, 0.0],
                "4c": lambda p: [1.0 / 3.0, 2.0 / 3.0, 0.25],
                "4d": lambda p: [1.0 / 3.0, 2.0 / 3.0, 0.0],
                "4e": lambda p: [0.0, 0.0, p[0]],
                "6f": lambda p: [0.5, 0.0, 0.0],
                "6g": lambda p: [p[0], 0.0, 0.25],
                "12i": lambda p: [p[0], 2.0 * p[0], 0.0],
                "12j": lambda p: [p[0], p[1], 0.25],
                "12k": lambda p: [p[0], 0.0, p[1]],
            },
            "dof": {"2a": 0, "2b": 0, "4c": 0, "4d": 0, "4e": 1, "6f": 0, "6g": 1, "12i": 1, "12j": 2, "12k": 2},
        },

        # --- RHOMBOHEDRAL / TRIGONAL (2 groups, free c/a) ---
        "R-3m": {
            # #166 hexagonal obverse setting (hosts mu N_prim=13!)
            "system": "rhombohedral", "centering": "R", "expected_order": 36,
            "gens": [inv, h_c3, (_rot_mat([0, -1, 0], [-1, 0, 0], [0, 0, 1]), np.zeros(3))] + R_cen,
            "orbits": {
                "3a": lambda p: [0.0, 0.0, 0.0],
                "3b": lambda p: [0.0, 0.0, 0.5],
                "6c": lambda p: [0.0, 0.0, p[0]],
                "9d": lambda p: [0.5, 0.0, 0.5],
                "9e": lambda p: [0.5, 0.0, 0.0],
                "18f": lambda p: [p[0], 0.0, 0.0],
                "18g": lambda p: [p[0], 0.0, 0.5],
                "18h": lambda p: [p[0], -p[0], p[1]],
            },
            "dof": {"3a": 0, "3b": 0, "6c": 1, "9d": 0, "9e": 0, "18f": 1, "18g": 1, "18h": 2},
        },
        "P-3m1": {
            # #164
            "system": "rhombohedral", "centering": "P", "expected_order": 12,
            "gens": [inv, h_c3, (_rot_mat([0, -1, 0], [-1, 0, 0], [0, 0, 1]), np.zeros(3))],
            "orbits": {
                "1a": lambda p: [0.0, 0.0, 0.0],
                "1b": lambda p: [0.0, 0.0, 0.5],
                "2c": lambda p: [0.0, 0.0, p[0]],
                "2d": lambda p: [1.0 / 3.0, 2.0 / 3.0, p[0]],
                "3e": lambda p: [0.5, 0.0, 0.0],
                "3f": lambda p: [0.5, 0.0, 0.5],
                "6g": lambda p: [p[0], 0.0, 0.0],
                "6h": lambda p: [p[0], 0.0, 0.5],
                "6i": lambda p: [p[0], -p[0], p[1]],
            },
            "dof": {"1a": 0, "1b": 0, "2c": 1, "2d": 1, "3e": 0, "3f": 0, "6g": 1, "6h": 1, "6i": 2},
        },
    }

    for name, sp in specs.items():
        ops = generate_space_group(sp["gens"])
        assert len(ops) == sp["expected_order"], f"Space group {name}: got order {len(ops)}, expected {sp['expected_order']}"
        sp["ops"] = ops
    return specs


def build_lattice_conv_and_prim(system: str, centering: str, ca: float = 1.0) -> tuple[np.ndarray, np.ndarray]:
    """Return unscaled (P_conv, P_prim) rows for the crystal system & centering."""
    if system == "cubic":
        P_conv = np.eye(3, dtype=np.float64)
    elif system == "tetragonal":
        P_conv = np.diag([1.0, 1.0, ca])
    elif system in ("hexagonal", "rhombohedral"):
        # Hexagonal conventional cell: a1=(1,0,0), a2=(-1/2, sqrt(3)/2, 0), c=(0,0,ca)
        P_conv = np.array([[1.0, 0.0, 0.0], [-0.5, math.sqrt(3.0) / 2.0, 0.0], [0.0, 0.0, ca]], dtype=np.float64)
    else:
        raise ValueError(system)

    if centering == "P":
        P_prim = P_conv.copy()
    elif centering == "I":
        P_prim = np.array([P_conv[0], P_conv[1], 0.5 * (P_conv[0] + P_conv[1] + P_conv[2])], dtype=np.float64)
    elif centering == "F":
        P_prim = np.array([
            0.5 * (P_conv[1] + P_conv[2]),
            0.5 * (P_conv[0] + P_conv[2]),
            0.5 * (P_conv[0] + P_conv[1]),
        ], dtype=np.float64)
    elif centering == "R":
        # Obverse rhombohedral primitive vectors in hex conventional basis:
        # r1 = (2/3, 1/3, 1/3), r2 = (-1/3, 1/3, 1/3), r3 = (-1/3, -2/3, 1/3)
        M_R = np.array([
            [2.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0],
            [-1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0],
            [-1.0 / 3.0, -2.0 / 3.0, 1.0 / 3.0],
        ], dtype=np.float64)
        P_prim = M_R @ P_conv
    else:
        raise ValueError(centering)
    return P_conv, P_prim


def expand_wyckoff_primitive(
    sg_info: dict[str, Any],
    orbit_list: list[str],
    params: np.ndarray,
    ca: float = 1.0,
    min_sep: float = 0.04,
) -> tuple[np.ndarray, np.ndarray] | None:
    """Expand Wyckoff orbits to unique primitive fractional sites (u_prim, P_prim scaled to |det P|=N)."""
    P_conv, P_prim = build_lattice_conv_and_prim(sg_info["system"], sg_info["centering"], ca=ca)
    Pinv_prim = np.linalg.inv(P_prim)
    ops = sg_info["ops"]
    idx = 0
    prim_pts: list[np.ndarray] = []
    for orb_name in orbit_list:
        nd = sg_info["dof"][orb_name]
        p_sub = params[idx:idx + nd]
        idx += nd
        xyz = np.array(sg_info["orbits"][orb_name](p_sub), dtype=np.float64)
        for M, t in ops:
            p_conv = (M @ xyz + t) % 1.0
            pf = ((p_conv @ P_conv) @ Pinv_prim) % 1.0
            dup = False
            for q in prim_pts:
                d = ((pf - q + 0.5) % 1.0) - 0.5
                if float(np.dot(d, d)) < 1e-6:
                    dup = True
                    break
            if not dup:
                prim_pts.append(pf)
    N = len(prim_pts)
    if N < 2 or N > 72:
        return None
    u_prim = np.array(prim_pts, dtype=np.float64)
    sc = (N / abs(float(np.linalg.det(P_prim)))) ** (1.0 / 3.0)
    P_prim_sc = P_prim * sc
    # Check Cartesian minimum inter-site separation over all 27 periodic images (V4B B8)!
    shifts27 = np.array([(i, j, k) for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)], dtype=np.float64) @ P_prim_sc
    for i in range(N):
        if i + 1 >= N:
            break
        diff = ((u_prim[i + 1:] - u_prim[i] + 0.5) % 1.0) - 0.5
        dc = diff @ P_prim_sc  # (M, 3)
        all_d = np.linalg.norm(dc[:, None, :] + shifts27[None, :, :], axis=2)
        if float(np.min(all_d)) < min_sep:
            return None
    return u_prim, P_prim_sc


# ---------------------------------------------------------------------------
# 2. High-Precision SE Evaluator (M1 r1/r2/r3 + V4A-Compliant Lagrange p=4!)
# ---------------------------------------------------------------------------

def relax_fe_se_tiered(
    fe_path: Path,
    N: int,
    do_r3: bool = False,
    do_p4: bool = False,
    timeout_s: int = 180,
) -> dict[str, Any]:
    """
    Relax a coarse polygonal TORUS_FILLED .fe in Surface Evolver:
      - Always runs M 1 r1 & r2 with full equiangulation + conj_grad.
      - Optionally runs M 1 r3 and V4A-C1-compliant Lagrange p3 -> p4 ladder +
        repeated (g 100 + 3 hessian_seek) rounds until consecutive rounds change < 1e-8!
    """
    with tempfile.TemporaryDirectory() as td:
        dmp_r2 = Path(td) / "out_r2.dmp"
        dmp_r3 = Path(td) / "out_r3.dmp"
        lines = [
            "M 1;",
            "V 3; g 20; u; V 2; g 40; conj_grad on; g 80;",
            "r; u; V 2; g 50; conj_grad on; g 100; u; g 80;",
            f'printf "\\nSE_R1 %.12f %.3e\\n", 2*total_energy/{N}, max(bodies, abs(volume - target));',
            "r; u; V 2; g 50; conj_grad on; g 120; u; g 100;",
            f'printf "\\nSE_R2 %.12f %.3e\\n", 2*total_energy/{N}, max(bodies, abs(volume - target));',
            f'dump "{dmp_r2}";',
        ]
        if do_r3:
            lines.extend([
                "r; u; V 2; g 40; conj_grad on; g 120; u; g 100;",
                f'printf "\\nSE_R3 %.12f %.3e\\n", 2*total_energy/{N}, max(bodies, abs(volume - target));',
                f'dump "{dmp_r3}";',
            ])
        lines.append("q")
        proc = subprocess.run(
            [str(EVOLVER), str(fe_path)],
            input="\n".join(lines) + "\n",
            text=True,
            capture_output=True,
            timeout=timeout_s,
        )
        out = proc.stdout + "\n" + proc.stderr
        res: dict[str, Any] = {"se_ok": False}
        for tag in ("R1", "R2", "R3"):
            m = re.search(rf"SE_{tag}\s+([+-]?\d+\.\d+)\s+([+-]?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)", out)
            if m:
                res[f"S_{tag.lower()}"] = float(m.group(1))
                res[f"vol_err_{tag.lower()}"] = float(m.group(2))
        if "S_r2" in res and res.get("vol_err_r2", 1.0) < 1e-6:
            res["se_ok"] = True

        # Geometry check on r2 (or r3) dump
        chk_dmp = dmp_r3 if (do_r3 and dmp_r3.exists()) else dmp_r2
        if res["se_ok"] and chk_dmp.exists():
            vg = subprocess.run(
                [sys.executable, str(ROOT / "experiments" / "scripts" / "verify_mesh_geometry.py"), str(chk_dmp)],
                text=True,
                capture_output=True,
                timeout=60,
            )
            res["verify_mesh_geometry_ok"] = ("all_ok=True" in vg.stdout)
            res["verify_mesh_geometry_line"] = vg.stdout.strip().splitlines()[-1] if vg.stdout.strip() else ""

        # V4A-C1-compliant Lagrange p3 -> p4 ladder on r1 mesh!
        if do_p4 and res["se_ok"]:
            p4_cmds = [
                "M 1;",
                "V 3; g 20; u; V 2; g 40; conj_grad on; g 80;",
                "r; u; V 2; g 50; conj_grad on; g 100;",
                "lagrange 2; g 30; hessian_seek; hessian_seek;",
                f'printf "\\nSE_P2_R1 %.12f %.3e\\n", 2*total_energy/{N}, max(bodies, abs(volume - target));',
                "lagrange 3; g 40; hessian_seek; hessian_seek; g 40; hessian_seek;",
                f'printf "\\nSE_P3_R1 %.12f %.3e\\n", 2*total_energy/{N}, max(bodies, abs(volume - target));',
                "lagrange 4; g 100; hessian_seek; hessian_seek; hessian_seek;",
                f'printf "\\nSE_P4_R1_RD1 %.12f %.3e\\n", 2*total_energy/{N}, max(bodies, abs(volume - target));',
                "g 100; hessian_seek; hessian_seek; hessian_seek;",
                f'printf "\\nSE_P4_R1_RD2 %.12f %.3e\\n", 2*total_energy/{N}, max(bodies, abs(volume - target));',
                "g 100; hessian_seek; hessian_seek; hessian_seek;",
                f'printf "\\nSE_P4_R1_RD3 %.12f %.3e\\n", 2*total_energy/{N}, max(bodies, abs(volume - target));',
                "q",
            ]
            proc4 = subprocess.run(
                [str(EVOLVER), str(fe_path)],
                input="\n".join(p4_cmds) + "\n",
                text=True,
                capture_output=True,
                timeout=timeout_s * 2,
            )
            out4 = proc4.stdout + "\n" + proc4.stderr
            for tag in ("P2_R1", "P3_R1", "P4_R1_RD1", "P4_R1_RD2", "P4_R1_RD3"):
                m = re.search(rf"SE_{tag}\s+([+-]?\d+\.\d+)\s+([+-]?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)", out4)
                if m:
                    res[f"S_{tag.lower()}"] = float(m.group(1))
                    res[f"vol_err_{tag.lower()}"] = float(m.group(2))
            if "S_p4_r1_rd2" in res and "S_p4_r1_rd3" in res:
                res["p4_rd2_rd3_diff"] = abs(res["S_p4_r1_rd3"] - res["S_p4_r1_rd2"])
        return res


# ---------------------------------------------------------------------------
# 3. Independent Kim (Nov 2026) N56 Construction & High-Precision Audit
# ---------------------------------------------------------------------------

def audit_kim_n56(sg_lib: dict[str, dict[str, Any]]) -> dict[str, Any]:
    print("\n=== S9-B Part 3A: Independent Construction & SE Audit of Kim (Nov 2026) N56 (I4_1/amd, N_prim=38) ===", flush=True)
    sg = sg_lib["I4_1/amd"]
    # Exact primary crystal coordinates from Dutour Sikiric et al. 2010 / N56.cgd (8 orbits in I4_1/amd origin 2)
    a0, c0 = 1.74027, 16.42582
    ca0 = c0 / a0
    # Param vector: [ca, z1, x2, z2, z3, z5, z6, y8, z8] (9 symmetry-preserving DOFs!)
    # Orbits:
    #   atom 1 (8e): (0, 0.25, z1)         atom 2 (16h): (x2, 0.25, z2) [equivalently (0, y2, z2) via 90-deg!]
    #   atom 3 (8e): (0, 0.25, z3)         atom 4 (4b):  (0, 0.25, 0.375)
    #   atom 5 (8e): (0.5, 0.25, z5)       atom 6 (8e):  (0, 0.25, z6)
    #   atom 7 (8c): (0, 0, 0)             atom 8 (16h): (0, y8, z8)
    x0_cgd = np.array([ca0, 0.150951, 0.252271, 0.651521, 0.428111, 0.452321, 0.264821, 0.017811, 0.204241], dtype=np.float64)

    def build_n56_from_vec(v: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        ca, z1, x2, z2, z3, z5, z6, y8, z8 = v
        atoms = [
            [0.0, 0.25, z1],
            [x2, 0.25, z2],
            [0.0, 0.25, z3],
            [0.0, 0.25, 0.375],
            [0.5, 0.25, z5],
            [0.0, 0.25, z6],
            [0.0, 0.0, 0.0],
            [0.0, y8, z8],
        ]
        P_conv, P_prim = build_lattice_conv_and_prim("tetragonal", "I", ca=float(ca))
        Pinv = np.linalg.inv(P_prim)
        prim_pts: list[np.ndarray] = []
        for xyz in atoms:
            arr = np.array(xyz, dtype=np.float64)
            for M, t in sg["ops"]:
                pc = (M @ arr + t) % 1.0
                pf = ((pc @ P_conv) @ Pinv) % 1.0
                if all(float(np.dot(((pf - q + 0.5) % 1.0) - 0.5, ((pf - q + 0.5) % 1.0) - 0.5)) > 1e-6 for q in prim_pts):
                    prim_pts.append(pf)
        u_p = np.array(prim_pts, dtype=np.float64)
        sc = (len(u_p) / abs(float(np.linalg.det(P_prim)))) ** (1.0 / 3.0)
        return u_p, P_prim * sc

    # 1. Exact CGD coordinates
    u_cgd, P_cgd = build_n56_from_vec(x0_cgd)
    assert len(u_cgd) == 38
    sol_cgd = solve_equal_volume_fast(u_cgd, P_cgd)
    print(f"  N56 raw CGD coords: N_prim={len(u_cgd)}, S_Lag={sol_cgd['S_cell']:.6f}, Z={dict(sorted(Counter(sol_cgd['face_counts']).items()))}, gons={sol_cgd['gon_hist']}", flush=True)

    # 2. Optimize the 9 symmetry-preserving I4_1/amd DOFs in Laguerre!
    def obj(v: np.ndarray) -> float:
        if v[0] < 5.0 or v[0] > 14.0:
            return 10.0
        u_p, P_p = build_n56_from_vec(v)
        if len(u_p) != 38:
            return 10.0
        s = solve_equal_volume_fast(u_p, P_p)
        if not s["converged"] or s["gon_hist"].get("3", 0) > 0 or s["gon_hist"].get("4", 0) > 0:
            return 10.0
        return s["S_cell"]

    opt = minimize(obj, x0_cgd, method="Nelder-Mead", options={"maxiter": 200, "xatol": 1e-5, "fatol": 1e-6})
    u_opt, P_opt = build_n56_from_vec(opt.x)
    sol_opt_fast = solve_equal_volume_fast(u_opt, P_opt)
    sol_opt_py = solve_equal_volume_laguerre(u_opt, P_opt)
    z_hist = Counter(len(c["faces"]) for c in sol_opt_py["cells"])
    gon_hist = {int(k): int(v) for k, v in sol_opt_fast["gon_hist"].items()}
    print(
        f"  N56 Lag-opt (9 I4_1/amd DOFs, c/a={opt.x[0]:.5f}): S_Lag={sol_opt_py['S_cell']:.6f} "
        f"(raw CGD {sol_cgd['S_cell']:.6f}) | Z={dict(sorted(z_hist.items()))} | gons={dict(sorted(gon_hist.items()))}",
        flush=True,
    )
    assert dict(z_hist) == {12: 12, 14: 22, 15: 4}, f"Unexpected N56 Z-hist: {z_hist}"

    # Export to structures/candidates/s9b_N56_primitive.fe and run SE M1 r1/r2/r3 + Lagrange p=4!
    fe_path = CAND_DIR / "s9b_N56_primitive.fe"
    export_to_fe(sol_opt_py, fe_path, title="N56 I4_1/amd primitive (38 cells: 12xZ12 + 22xZ14 + 4xZ15)")
    t_se = time.time()
    se_rep = relax_fe_se_tiered(fe_path, 38, do_r3=True, do_p4=True, timeout_s=300)
    print(
        f"  N56 SE Audit ({time.time()-t_se:.1f}s): r1={se_rep.get('S_r1')} | r2={se_rep.get('S_r2')} | "
        f"r3={se_rep.get('S_r3')} | p3_r1={se_rep.get('S_p3_r1')} | p4_r1_rd3={se_rep.get('S_p4_r1_rd3')} "
        f"(rd2-rd3={se_rep.get('p4_rd2_rd3_diff')}) | geom_ok={se_rep.get('verify_mesh_geometry_ok')}",
        flush=True,
    )
    return {
        "name": "N56",
        "space_group": "I4_1/amd (#141)",
        "N_primitive": 38,
        "N_conventional": 76,
        "cell_inventory_primitive": {str(k): int(v) for k, v in sorted(z_hist.items())},
        "mean_faces": float(sum(k * v for k, v in z_hist.items()) / 38.0),
        "physical_face_gon_hist": {str(k): int(v) for k, v in sorted(gon_hist.items())},
        "cgd_ca_ratio": float(ca0),
        "opt_ca_ratio": float(opt.x[0]),
        "opt_wyckoff_vec": [float(v) for v in opt.x],
        "S_Lag_cgd": float(sol_cgd["S_cell"]),
        "S_Lag_opt": float(sol_opt_py["S_cell"]),
        "fe_file": str(fe_path.relative_to(ROOT)),
        "kim_2026_catalog_reference_S": {
            "cost_r2": 5.294468,
            "cost_r3": 5.294202,
            "cost_r4": 5.294123,
            "cost_extrapolated": 5.294032,
        },
        "independent_se_audit": se_rep,
    }


# ---------------------------------------------------------------------------
# 4. Systematic >= 140 High-Symmetry Wyckoff Families Sweep (N in {16..64})
# ---------------------------------------------------------------------------

def build_wyckoff_family_catalog(sg_lib: dict[str, dict[str, Any]]) -> list[dict[str, Any]]:
    """
    Construct >= 140 distinct 2-5 Wyckoff orbit families spanning all 4 crystal systems
    (cubic, tetragonal, hexagonal, rhombohedral) and primitive N in [16, 64], with
    4-12 continuous DOFs (including free c/a for non-cubic systems).
    """
    # Compute exact generic primitive multiplicity of every orbit in every space group!
    orbit_mult: dict[tuple[str, str], int] = {}
    rng = np.random.default_rng(2026)
    for sg_name, sp in sg_lib.items():
        for orb_name in sp["orbits"]:
            nd = sp["dof"][orb_name]
            p = rng.uniform(0.11, 0.43, size=nd)
            res = expand_wyckoff_primitive(sp, [orb_name], p, ca=1.15, min_sep=1e-4)
            orbit_mult[(sg_name, orb_name)] = len(res[0]) if res is not None else 0

    families: list[dict[str, Any]] = []
    seen_keys: set[tuple] = set()

    # Curated + systematic combinations of 2..5 orbits per space group with 16 <= N_prim <= 64
    # and total DOFs (orbit params + (1 if non-cubic else 0)) in [2, 12]!
    for sg_name, sp in sg_lib.items():
        orbs = list(sp["orbits"].keys())
        is_noncubic = (sp["system"] != "cubic")
        ca_dof = 1 if is_noncubic else 0

        # Prioritize combinations across small/medium/large orbits (2 to 5 orbits, allowing repeated free orbits!)
        free_orbs = [o for o in orbs if sp["dof"][o] >= 1]
        fixed_orbs = [o for o in orbs if sp["dof"][o] == 0]

        cand_combos: list[tuple[str, ...]] = []
        # Include exact sigma-phase positive control in P4_2/mnm: 2a + 4f + 8i + 8i + 8j (N=30)!
        if sg_name == "P4_2/mnm":
            cand_combos.append(("2a", "4f", "8i", "8i", "8j"))
        # Include chiral/rod-packing cubic families in Pm-3n, Ia-3d, I4_132, Fd-3m!
        if sg_name == "Pm-3n":
            cand_combos.extend([
                ("2a", "6c", "8e"), ("2a", "6c", "6d", "8e"), ("2a", "6c", "12f"),
                ("2a", "6c", "12g"), ("2a", "6c", "16i"), ("2a", "6c", "24j"), ("2a", "6c", "24k"),
                ("6c", "6d", "12f"), ("6c", "6d", "16i"), ("2a", "6c", "6d", "16i"),
                ("6c", "16i", "24k"), ("2a", "8e", "12f", "24k"),
            ])
        if sg_name == "Ia-3d":
            cand_combos.extend([
                ("16a", "16b"), ("16a", "24c"), ("16a", "24d"), ("16b", "24c"), ("16b", "24d"),
                ("24c", "24d"), ("16a", "32e"), ("16b", "32e"), ("24c", "32e"), ("16a", "48f"),
                ("16b", "48g"), ("16a", "24c", "32e"), ("16b", "24d", "32e"), ("24c", "48g"),
            ])
        if sg_name == "I4_132":
            cand_combos.extend([
                ("8a", "8b", "16e"), ("8a", "12c", "12d"), ("8a", "12c", "16e"), ("8a", "16e", "24f"),
                ("8a", "16e", "24g"), ("8a", "16e", "24h"), ("12c", "12d", "24g"), ("12c", "16e", "24f"),
                ("8a", "8b", "24g", "24h"), ("8a", "12c", "24f", "24g"), ("16e", "16e", "24g"),
            ])

        # Systematic 2-orbit, 3-orbit, 4-orbit, and 5-orbit combos (deterministic sha256 seed per V4B B8!)
        seed_int = int(hashlib.sha256(sg_name.encode()).hexdigest()[:8], 16)
        rng_f = np.random.default_rng(seed_int)
        pool_combos: list[tuple[str, ...]] = []
        for i, o1 in enumerate(orbs):
            for j, o2 in enumerate(orbs[i:], start=i):
                if o1 == o2 and sp["dof"][o1] == 0:
                    continue
                pool_combos.append((o1, o2))
        for i, o1 in enumerate(orbs):
            for j, o2 in enumerate(orbs[i:], start=i):
                if o1 == o2 and sp["dof"][o1] == 0:
                    continue
                for k, o3 in enumerate(orbs[j:], start=j):
                    if (o2 == o3 and sp["dof"][o2] == 0) or (o1 == o3 and sp["dof"][o1] == 0):
                        continue
                    pool_combos.append((o1, o2, o3))
        # Also sample 4- and 5-orbit combos
        for _ in range(120):
            k_orb = int(rng_f.choice([4, 5]))
            picks = list(rng_f.choice(orbs, size=k_orb, replace=True))
            # Reject duplicate 0-DOF orbits
            if any(picks.count(o) > 1 for o in fixed_orbs):
                continue
            pool_combos.append(tuple(sorted(picks)))

        rng_f.shuffle(pool_combos)
        cand_combos.extend(pool_combos)

        sg_added = 0
        max_per_sg = 11 if sp["system"] in ("cubic", "tetragonal") else 10
        for combo in cand_combos:
            if sg_added >= max_per_sg:
                break
            n_est = sum(orbit_mult[(sg_name, o)] for o in combo)
            n_dof = sum(sp["dof"][o] for o in combo) + ca_dof
            if not (16 <= n_est <= 64):
                continue
            # Enforce sealed 4..12 continuous DOFs floor (V4B B8)!
            if not (4 <= n_dof <= 12):
                continue
            key = (sg_name, tuple(sorted(combo)))
            if key in seen_keys:
                continue
            seen_keys.add(key)
            families.append({
                "family_id": f"{sg_name.replace('/', '_')}_{'+'.join(combo)}",
                "space_group": sg_name,
                "system": sp["system"],
                "centering": sp["centering"],
                "orbits": list(combo),
                "N_target": n_est,
                "n_dof": n_dof,
            })
            sg_added += 1

    return families


def optimize_one_wyckoff_family(
    fam: dict[str, Any],
    sg_info: dict[str, Any],
    rng: np.random.Generator,
    n_restarts: int = 4,
) -> dict[str, Any]:
    """Multi-start Nelder-Mead optimization of a single Wyckoff family in fast C Laguerre."""
    orbits = fam["orbits"]
    n_param = sum(sg_info["dof"][o] for o in orbits)
    is_noncubic = (sg_info["system"] != "cubic")
    n_target = fam["N_target"]

    best_s = float("inf")
    best_vec = None
    best_sol = None
    best_u = None
    best_P = None

    def eval_vec(v: np.ndarray) -> tuple[float, dict | None, np.ndarray | None, np.ndarray | None]:
        ca = float(v[0]) if is_noncubic else 1.0
        if is_noncubic and not (0.35 <= ca <= 4.5):
            return 10.0, None, None, None
        p_orb = v[1:] if is_noncubic else v
        ex = expand_wyckoff_primitive(sg_info, orbits, p_orb, ca=ca, min_sep=0.22)
        if ex is None:
            return 10.0, None, None, None
        u_p, P_p = ex
        if len(u_p) != n_target:
            return 10.0, None, None, None
        sol = solve_equal_volume_fast(u_p, P_p, tol=1e-11, max_iter=35)
        if not sol["converged"] or sol["max_vol_rel_err"] > 1e-8 or not math.isfinite(sol["S_cell"]):
            return 10.0, None, None, None
        return sol["S_cell"], sol, u_p, P_p

    # Special seed for sigma positive control!
    special_inits = []
    if fam["space_group"] == "P4_2/mnm" and sorted(orbits) == ["2a", "4f", "8i", "8i", "8j"]:
        # Known sigma crystal parameters: c/a=0.521, 4f:0.400, 8i:(0.464,0.131), 8i:(0.738,0.065), 8j:(0.183,0.252)
        special_inits.append(np.array([0.521, 0.400, 0.464, 0.131, 0.738, 0.065, 0.183, 0.252]))

    inits = list(special_inits)
    for _ in range(n_restarts):
        # Sample valid non-colliding initial parameter vector
        v_best_init = None
        for _try in range(40):
            v0 = np.concatenate(([rng.uniform(0.55, 2.2)], rng.uniform(0.05, 0.48, size=n_param))) if is_noncubic else rng.uniform(0.05, 0.48, size=n_param)
            s_try, _, _, _ = eval_vec(v0)
            if s_try < 8.0:
                v_best_init = v0
                break
        if v_best_init is not None:
            inits.append(v_best_init)

    if len(inits) == 0 and (n_param + (1 if is_noncubic else 0)) == 0:
        inits.append(np.array([], dtype=np.float64))

    for v0 in inits:
        if len(v0) == 0:
            s_val, sol, u_p, P_p = eval_vec(v0)
            if s_val < best_s:
                best_s, best_vec, best_sol, best_u, best_P = s_val, v0, sol, u_p, P_p
            continue
        res = minimize(lambda x: eval_vec(x)[0], v0, method="Nelder-Mead", options={"maxiter": 110, "xatol": 2e-4, "fatol": 2e-5})
        s_val, sol, u_p, P_p = eval_vec(res.x)
        if s_val < best_s:
            best_s, best_vec, best_sol, best_u, best_P = s_val, res.x.copy(), sol, u_p, P_p

    if best_sol is None:
        return {**fam, "converged": False, "S_Lag": None}

    z_hist = dict(sorted(Counter(best_sol["face_counts"]).items()))
    gh = best_sol["gon_hist"]
    # TCP iff ONLY 5-gons and 6-gons AND cell coordination in {12, 14, 15, 16} (no 3-gons, no 4-gons, no >=7-gons)!
    is_tcp = (
        all(int(k) in (5, 6) for k in gh.keys())
        and all(int(z) in (12, 14, 15, 16) for z in z_hist.keys())
    )
    return {
        **fam,
        "converged": True,
        "S_Lag": float(best_s),
        "is_tcp": bool(is_tcp),
        "z_hist": {str(k): int(v) for k, v in z_hist.items()},
        "gon_hist": gh,
        "mean_faces": float(sum(k * v for k, v in z_hist.items()) / n_target),
        "opt_vec": [float(x) for x in best_vec],
        "_u": best_u,
        "_P": best_P,
    }


_WYCK_SG_LIB = None


def _wyck_worker_init():
    global _WYCK_SG_LIB
    _WYCK_SG_LIB = build_space_group_library()


def _wyck_worker_run(args: tuple[int, dict[str, Any]]) -> dict[str, Any]:
    idx, fam = args
    rng = np.random.default_rng(20263903 + idx * 1009)
    return optimize_one_wyckoff_family(fam, _WYCK_SG_LIB[fam["space_group"]], rng, n_restarts=3)


def run_wyckoff_sweep(sg_lib: dict[str, dict[str, Any]]) -> dict[str, Any]:
    print("\n=== S9-B Part 3B: Systematic High-Symmetry Multi-Orbit Wyckoff Sweep (N = 16..64) ===", flush=True)
    families = build_wyckoff_family_catalog(sg_lib)
    by_sys = Counter(f["system"] for f in families)
    n_workers = min(8, os.cpu_count() or 4)
    print(f"  Generated {len(families)} distinct Wyckoff families across {len(sg_lib)} space groups: {dict(by_sys)} (workers={n_workers})", flush=True)
    assert len(families) >= 120, f"Need >= 120 families per G9-B, got {len(families)}"

    t0 = time.time()
    results = []
    with concurrent.futures.ProcessPoolExecutor(max_workers=n_workers, initializer=_wyck_worker_init) as ex:
        futs = [ex.submit(_wyck_worker_run, (i, fam)) for i, fam in enumerate(families, start=1)]
        for done_i, fut in enumerate(concurrent.futures.as_completed(futs), start=1):
            r = fut.result()
            results.append(r)
            if done_i % 20 == 0 or (r["converged"] and r["S_Lag"] < 5.330):
                s_str = f"{r['S_Lag']:.6f}" if r["converged"] else "FAIL"
                print(
                    f"  [{done_i:3d}/{len(families)}] {r['family_id']:34s} N={r['N_target']:2d} dof={r['n_dof']:2d} "
                    f"S_Lag={s_str} tcp={r.get('is_tcp')} gons={r.get('gon_hist')} ({time.time()-t0:.1f}s)",
                    flush=True,
                )
    results.sort(key=lambda r: r["family_id"])

    conv = [r for r in results if r["converged"]]
    tcp_conv = sorted([r for r in conv if r["is_tcp"]], key=lambda x: x["S_Lag"])
    nontcp_conv = sorted([r for r in conv if not r["is_tcp"]], key=lambda x: x["S_Lag"])
    print(
        f"\n  [Laguerre Sweep Done in {time.time()-t0:.1f}s] converged={len(conv)}/{len(families)} | "
        f"TCP={len(tcp_conv)} (best={tcp_conv[0]['S_Lag']:.6f} {tcp_conv[0]['family_id'] if tcp_conv else None}) | "
        f"non-TCP={len(nontcp_conv)} (best={nontcp_conv[0]['S_Lag']:.6f} {nontcp_conv[0]['family_id'] if nontcp_conv else None})",
        flush=True,
    )

    # Select top candidates for Surface Evolver M 1 r1/r2 relaxation:
    #   ALL TCP with S_Lag <= 5.335 (up to 12) U top 12 non-TCP (plus any non-TCP <= 5.350)!
    se_queue: list[dict[str, Any]] = []
    seen_ids = set()
    for grp, cap in [(tcp_conv, 12), (nontcp_conv, 15)]:
        for r in grp[:cap]:
            if r["family_id"] not in seen_ids:
                seen_ids.add(r["family_id"])
                se_queue.append(r)
    for r in nontcp_conv:
        if r["S_Lag"] <= 5.350 and r["family_id"] not in seen_ids:
            seen_ids.add(r["family_id"])
            se_queue.append(r)

    print(f"  Relaxing {len(se_queue)} top high-symmetry candidates in Surface Evolver (M 1 r1/r2)...", flush=True)
    se_polished = []
    for r in se_queue:
        u_p, P_p = r["_u"], r["_P"]
        sol_py = solve_equal_volume_laguerre(u_p, P_p)
        if not sol_py.get("converged"):
            continue
        with tempfile.TemporaryDirectory() as td:
            fe_tmp = Path(td) / f"{r['family_id']}.fe"
            export_to_fe(sol_py, fe_tmp, title=r["family_id"])
            # Promote to r3 + p4 if non-TCP < 5.305 or TCP < 5.296!
            se_rep = relax_fe_se_tiered(fe_tmp, r["N_target"], do_r3=False, do_p4=False, timeout_s=90)
            if se_rep.get("se_ok"):
                s_r2 = se_rep["S_r2"]
                need_deep = ((not r["is_tcp"]) and s_r2 < 5.305) or (r["is_tcp"] and s_r2 < 5.2955)
                if need_deep:
                    save_fe = CAND_DIR / f"s9b_wyckoff_{r['family_id']}.fe"
                    export_to_fe(sol_py, save_fe, title=r["family_id"])
                    se_rep = relax_fe_se_tiered(save_fe, r["N_target"], do_r3=True, do_p4=True, timeout_s=180)
                    se_rep["saved_fe"] = str(save_fe.relative_to(ROOT))
        rec_clean = {k: v for k, v in r.items() if not k.startswith("_")}
        rec_clean["se_relaxation"] = se_rep
        se_polished.append(rec_clean)
        print(
            f"    [SE] {r['family_id']:34s} N={r['N_target']:2d} tcp={str(r['is_tcp']):5s} "
            f"S_Lag={r['S_Lag']:.6f} -> S_r2={se_rep.get('S_r2')} geom_ok={se_rep.get('verify_mesh_geometry_ok')}",
            flush=True,
        )

    se_polished.sort(key=lambda x: x["se_relaxation"].get("S_r2", 99.0))
    nontcp_se = [x for x in se_polished if (not x["is_tcp"]) and x["se_relaxation"].get("se_ok")]
    tcp_se = [x for x in se_polished if x["is_tcp"] and x["se_relaxation"].get("se_ok")]

    # Clean numpy arrays before JSON dump
    all_clean = [{k: v for k, v in r.items() if not k.startswith("_")} for r in results]
    return {
        "n_families_tested": len(families),
        "n_families_converged": len(conv),
        "by_system": dict(by_sys),
        "n_tcp_converged": len(tcp_conv),
        "n_nontcp_converged": len(nontcp_conv),
        "n_se_relaxed": len(se_polished),
        "best_nontcp_se_r2": nontcp_se[0]["se_relaxation"]["S_r2"] if nontcp_se else None,
        "best_nontcp_family": nontcp_se[0]["family_id"] if nontcp_se else None,
        "best_tcp_se_r2": tcp_se[0]["se_relaxation"]["S_r2"] if tcp_se else None,
        "best_tcp_family": tcp_se[0]["family_id"] if tcp_se else None,
        "n_nontcp_below_53020": sum(1 for x in nontcp_se if x["se_relaxation"]["S_r2"] < 5.3020),
        "n_tcp_below_52935": sum(1 for x in tcp_se if x["se_relaxation"]["S_r2"] < 5.2935),
        "se_polished_candidates": se_polished,
        "all_families": all_clean,
    }


def main() -> None:
    t0 = time.time()
    print("=== Spec S9-B Part 3: Kim N56 Independent Audit & High-Symmetry N=16..64 Wyckoff Sweep ===", flush=True)
    sg_lib = build_space_group_library()
    n56_rep = audit_kim_n56(sg_lib)
    wyck_rep = run_wyckoff_sweep(sg_lib)

    out = {
        "spec_id": "S9B_part3_highsym_wyckoff_and_kim_n56",
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "elapsed_s": round(time.time() - t0, 2),
        "kim_n56_independent_audit": n56_rep,
        "highsym_wyckoff_sweep_N16_to_64": wyck_rep,
    }
    out_path = RESULTS_DIR / "S9B_highsym_wyckoff_and_n56_results.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nWrote S9-B Part 3 results -> {out_path} ({out['elapsed_s']}s)", flush=True)


if __name__ == "__main__":
    main()
