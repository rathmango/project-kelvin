#!/usr/bin/env python3
"""Replay only Kelvin Gate 19A-1 using mpmath.iv, without building the C99 backend.

The pinned S19a module also imports NumPy and SymPy at module scope.
"""
import hashlib
import io
import json
import sys
from contextlib import redirect_stdout
from pathlib import Path

if not __debug__:
    raise RuntimeError("Python assertions must be enabled (do not pass -O).")

EXPERIMENTS = Path(__file__).resolve().parents[2] / "experiments"
CERT = EXPERIMENTS / "results/S19a_kelvin_weierstrass_cert.json"
SOURCE = EXPERIMENTS / "scripts/s19a_kelvin_exact_weierstrass_cert.py"
CERT_SHA256 = "3e09c7fa0b331d022ba3ed2b8ec903e5875434cb76140e25c36a2b3b357b4525"
SOURCE_SHA256 = "fd806df3984097deab15153c74dbd0fd4b0c4fa2d459412b26a9fae77ac097c5"


def main():
    raw = CERT.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == CERT_SHA256, "S19a certificate hash mismatch"
    assert hashlib.sha256(SOURCE.read_bytes()).hexdigest() == SOURCE_SHA256, "S19a source hash mismatch"
    saved = json.loads(raw)

    sys.dont_write_bytecode = True
    sys.path.insert(0, str(SOURCE.parent))
    import s19a_kelvin_exact_weierstrass_cert as gate

    assert Path(gate.__file__).resolve() == SOURCE
    # Keep the replay summary independent of the gate's progress and timing output.
    with redirect_stdout(io.StringIO()):
        kw = gate.KelvinWeierstrassIV()
        g1 = gate.certify_gate_19a1(kw)
    assert g1 == saved["gate_19A_1"], "Gate 19A-1 replay mismatch"
    assert g1["S_cell_iv"] == ["5.30627602005238312389915", "5.30627602005680429263751"]
    assert g1["embedded_certified"] is True
    print(f"VERIFIED Gate 19A-1: S_cell_iv = {g1['S_cell_iv']}, embedded_certified = True")


if __name__ == "__main__":
    main()
