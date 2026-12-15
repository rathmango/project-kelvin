#!/usr/bin/env bash
# ==============================================================================
# Deterministic Isolated Reproducibility Runner for Project Kelvin — Paper 3
#
# Execution guarantees:
#   1. Copies the verification tree into an isolated temporary directory so the
#      working tree is never mutated and zero .so / __pycache__ artifacts leak.
#   2. Removes any pre-existing *.so shared libraries before and after each stage.
#   3. Executes downstream verifiers before upstream regenerators so pinned
#      upstream certificate SHA-256 digests (which include wall_seconds) remain
#      intact prior to upstream re-execution:
#        - Default:          a1_r2_accounting.py (static check of the two Gate G8 / G9 supplement
#                            documents, interior paths and ray path, against the shipped files,
#                            including the completeness of the G8 tables against the source; reads only)
#                            -> s20v2_a1_subthreshold_witness.py (exact G1 witness, no pins)
#                            -> s20v2_a1_exact_expansion_identity.py (exact K(t) identity, no pins)
#                            -> s23_stage2_3_verify.py -> s22_stage1_verify.py
#                            -> s21_stage0_verify.py
#        - --with-gate20b:   s21_gate20b_certify_stability.py
#        - --with-existence: s21_gate20a2c_certify_contraction.py
#                            -> s21_gate20a2b_certify_inverse.py
#        - --with-surrogate: s20v4_gate20a2a_supplement.py
#                            -> s20v2_gate20a2a_certify_surrogate.py
#        - --with-kelvin:    s19a_kelvin_exact_weierstrass_cert.py
#        - --all:            enables --with-gate20b, --with-existence, --with-surrogate,
#                            --with-kelvin, i.e. the full eight-stage chain
#                            s23 -> s22 -> s21_stage0 -> 20b -> 20a2c -> 20a2b
#                            -> 20a2a supplement -> 20a2a (most upstream last), then s19a
#   4. Compares every non-timing JSON leaf field bit-for-bit against the frozen
#      archival certificates.
# ==============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "${SCRIPT_DIR}/../.." && pwd)"

WITH_GATE20B=0
WITH_EXISTENCE=0
WITH_SURROGATE=0
WITH_KELVIN=0
for arg in "$@"; do
  case "$arg" in
    --with-gate20b)
      WITH_GATE20B=1
      ;;
    --with-existence)
      WITH_EXISTENCE=1
      ;;
    --with-surrogate)
      WITH_SURROGATE=1
      ;;
    --with-kelvin)
      WITH_KELVIN=1
      ;;
    --all)
      WITH_GATE20B=1
      WITH_EXISTENCE=1
      WITH_SURROGATE=1
      WITH_KELVIN=1
      ;;
    -h|--help)
      echo "Usage: bash paper3/scripts/reproduce_all.sh [--with-gate20b] [--with-existence] [--with-surrogate] [--with-kelvin] [--all]"
      echo "  Default          : a1_r2_accounting.py (static check of the two Gate G8 / G9 supplement documents)"
      echo "                     + s20v2_a1_subthreshold_witness.py (exact Gate G1 witness, 1009/1009)"
      echo "                     + s20v2_a1_exact_expansion_identity.py (exact Amendment A1 expansion identity, 2594/2594; ~15 min)"
      echo "                     + s23_stage2_3_verify.py (464/464) + s22_stage1_verify.py (499/499) + s21_stage0_verify.py (204/204)"
      echo "  --with-gate20b   : also run s21_gate20b_certify_stability.py (303/303)"
      echo "  --with-existence : also run s21_gate20a2c_certify_contraction.py (186/186)"
      echo "                     and s21_gate20a2b_certify_inverse.py (1408/1408)"
      echo "  --with-surrogate : also run s20v4_gate20a2a_supplement.py (167/167)"
      echo "                     and s20v2_gate20a2a_certify_surrogate.py (3614/3614; ~70-115 min)"
      echo "  --with-kelvin    : also run s19a_kelvin_exact_weierstrass_cert.py (368/368; requires sympy>=1.12)"
      echo "  --all            : enable --with-gate20b, --with-existence, --with-surrogate, and --with-kelvin"
      echo "                     (full eight-stage chain 20a2a -> 20a2a supplement -> 20a2b -> 20a2c -> 20b"
      echo "                      -> s21_stage0 -> s22_stage1 -> s23_stage2_3, executed downstream-first)"
      echo "  Env: PYTHON_BIN=/path/to/python3 (defaults to \${ROOT_DIR}/.venv/bin/python or python3)"
      exit 0
      ;;
    *)
      echo "Unknown option: $arg" >&2
      exit 2
      ;;
  esac
done

if [[ -z "${PYTHON_BIN:-}" ]]; then
  if [[ -x "${ROOT_DIR}/.venv/bin/python" ]]; then
    PYTHON_BIN="${ROOT_DIR}/.venv/bin/python"
  else
    PYTHON_BIN="${PYTHON_BIN:-$(command -v python3)}"
  fi
fi

if ! command -v clang >/dev/null 2>&1; then
  echo "[ERROR] clang is required on PATH to compile C99 interval cores." >&2
  exit 1
fi

export PYTHONDONTWRITEBYTECODE=1

WORK_TMP="$(mktemp -d "${TMPDIR:-/tmp}/paper3_repro.XXXXXX")"
cleanup() {
  rm -rf "${WORK_TMP}"
}
trap cleanup EXIT

echo "=== Project Kelvin Paper 3 — Isolated Verification Runner ==="
echo "  Source root : ${ROOT_DIR}"
echo "  Temp workdir: ${WORK_TMP}"
echo "  Python      : ${PYTHON_BIN} ($(${PYTHON_BIN} --version 2>&1))"
echo "  Clang       : $(clang --version | head -n 1)"

mkdir -p "${WORK_TMP}/experiments/scripts" \
         "${WORK_TMP}/experiments/results" \
         "${WORK_TMP}/structures/certificates" \
         "${WORK_TMP}/docs/proofs" \
         "${WORK_TMP}/docs/specs"

cp -p "${ROOT_DIR}/experiments/scripts/"*.py "${WORK_TMP}/experiments/scripts/"
cp -p "${ROOT_DIR}/experiments/scripts/"*.c  "${WORK_TMP}/experiments/scripts/"
cp -p "${ROOT_DIR}/experiments/scripts/"*.h  "${WORK_TMP}/experiments/scripts/"
cp -p "${ROOT_DIR}/experiments/results/"S19*.json "${WORK_TMP}/experiments/results/" 2>/dev/null || true
cp -p "${ROOT_DIR}/experiments/results/"S20*.json "${WORK_TMP}/experiments/results/"
cp -p "${ROOT_DIR}/experiments/results/"S21*.json "${WORK_TMP}/experiments/results/"
cp -p "${ROOT_DIR}/experiments/results/"S22*.json "${WORK_TMP}/experiments/results/"
cp -p "${ROOT_DIR}/experiments/results/"S23*.json "${WORK_TMP}/experiments/results/"
cp -p "${ROOT_DIR}/structures/certificates/s20v2_a15_rect48_y3reg_"*.json "${WORK_TMP}/structures/certificates/"
cp -p "${ROOT_DIR}/docs/proofs/S21_analytic_S1_S3_S8_and_LM2017_gap.md" "${WORK_TMP}/docs/proofs/"
cp -p "${ROOT_DIR}/docs/proofs/S22_stage1_nonlinear_local_minimality_proof.md" "${WORK_TMP}/docs/proofs/"
cp -p "${ROOT_DIR}/docs/proofs/S23_stage2_3_l1_local_minimality_proof.md" "${WORK_TMP}/docs/proofs/"
cp -p "${ROOT_DIR}/docs/specs/S20v"*.md "${WORK_TMP}/docs/specs/" 2>/dev/null || true
cp -p "${ROOT_DIR}/docs/specs/S21_"*.md "${WORK_TMP}/docs/specs/" 2>/dev/null || true
cp -p "${ROOT_DIR}/docs/specs/S22_"*.md "${WORK_TMP}/docs/specs/" 2>/dev/null || true
cp -p "${ROOT_DIR}/docs/specs/S23_"*.md "${WORK_TMP}/docs/specs/" 2>/dev/null || true

rm -f "${WORK_TMP}/experiments/scripts/"*.so
rm -rf "${WORK_TMP}/experiments/scripts/__pycache__"

compare_cert_leaves() {
  local ref_json="$1"
  local new_json="$2"
  local label="$3"
  "${PYTHON_BIN}" - "$ref_json" "$new_json" "$label" <<'PY'
import json, sys
from decimal import Decimal

ref_path, new_path, label = sys.argv[1], sys.argv[2], sys.argv[3]
ref = json.loads(open(ref_path, encoding="utf-8").read(), parse_float=Decimal)
new = json.loads(open(new_path, encoding="utf-8").read(), parse_float=Decimal)

TIMING_KEYS = {"wall_seconds", "wall_s", "runtime_sec"}
matched = 0
diffs = []

def walk(a, b, path=""):
    global matched
    if isinstance(a, dict) and isinstance(b, dict):
        if set(a.keys()) != set(b.keys()):
            diffs.append(f"{path}: key mismatch {set(a.keys()) ^ set(b.keys())}")
            return
        for k in sorted(a.keys()):
            if k in TIMING_KEYS:
                continue
            walk(a[k], b[k], f"{path}.{k}" if path else k)
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            diffs.append(f"{path}: len {len(a)} != {len(b)}")
            return
        for i, (x, y) in enumerate(zip(a, b)):
            walk(x, y, f"{path}[{i}]")
    else:
        if type(a) is type(b) and a == b:
            matched += 1
        else:
            diffs.append(f"{path}: archived={a!r} vs regenerated={b!r}")

walk(ref, new)
if diffs:
    print(f"[FAIL] {label}: {len(diffs)} non-timing leaf mismatch(es):")
    for d in diffs[:20]:
        print("  ", d)
    sys.exit(1)
print(f"[PASS] {label}: {matched}/{matched} non-timing leaf values match bit-for-bit!")
PY
}

run_stage() {
  local step_title="$1"
  local script_name="$2"
  local cert_name="$3"
  echo ""
  echo "${step_title}"
  rm -f "${WORK_TMP}/experiments/scripts/"*.so
  (cd "${WORK_TMP}" && "${PYTHON_BIN}" "${WORK_TMP}/experiments/scripts/${script_name}")
  rm -f "${WORK_TMP}/experiments/scripts/"*.so
  compare_cert_leaves \
    "${ROOT_DIR}/experiments/results/${cert_name}" \
    "${WORK_TMP}/experiments/results/${cert_name}" \
    "${cert_name}"
}

echo ""
echo "[Static] Checking paper3/supplement/A1_R2_INTERIOR_ACCOUNTING.md (Gate G8 interior accounting table, Gate G9 macro-change lists) and paper3/supplement/A1_R3_RAY_ACCOUNTING.md (Gate G8 table of the shifted-ray path, completeness of all G8 tables against the source) against the shipped sources, certificates and macro files (reads only; nothing is executed from the certifiers)..."
"${PYTHON_BIN}" "${ROOT_DIR}/paper3/scripts/a1_r2_accounting.py"

run_stage \
  "[Step 0] Running s20v2_a1_subthreshold_witness.py (exact rational Gate G1 witness on the pinned inputs; reads no certificate)..." \
  "s20v2_a1_subthreshold_witness.py" \
  "S20v2_A1_subthreshold_witness.json"

run_stage \
  "[Step 0b] Running s20v2_a1_exact_expansion_identity.py (exact K(t)[c2, c3, dp] expansion of the certifier's corner residual model; reads and writes no pinned certificate)..." \
  "s20v2_a1_exact_expansion_identity.py" \
  "S20v2_A1_exact_expansion_identity.json"

run_stage \
  "[Step 1] Running s23_stage2_3_verify.py (runs first to preserve upstream S22_stage1 & S21_stage0 SHA-256 pins)..." \
  "s23_stage2_3_verify.py" \
  "S23_stage2_3_certificate.json"

run_stage \
  "[Step 2] Running s22_stage1_verify.py (runs second to preserve upstream S21_stage0 SHA-256 pin)..." \
  "s22_stage1_verify.py" \
  "S22_stage1_certificate.json"

run_stage \
  "[Step 3] Running s21_stage0_verify.py..." \
  "s21_stage0_verify.py" \
  "S21_stage0_certificate.json"

if [[ "${WITH_GATE20B}" -eq 1 ]]; then
  run_stage \
    "[Optional --with-gate20b] Running s21_gate20b_certify_stability.py (8-block 93,056-DOF inertia)..." \
    "s21_gate20b_certify_stability.py" \
    "S21_gate20b_theorem20b_certificate.json"
fi

if [[ "${WITH_EXISTENCE}" -eq 1 ]]; then
  run_stage \
    "[Optional --with-existence 1/2] Running s21_gate20a2c_certify_contraction.py (two-norm contraction, preserving S21_gate20a2b SHA-256 pin)..." \
    "s21_gate20a2c_certify_contraction.py" \
    "S21_gate20a2c_theorem20a_certificate.json"

  run_stage \
    "[Optional --with-existence 2/2] Running s21_gate20a2b_certify_inverse.py (A1g linearized inverse & Mellin-Plancherel bounds)..." \
    "s21_gate20a2b_certify_inverse.py" \
    "S21_gate20a2b_inverse_certificate.json"
fi

if [[ "${WITH_SURROGATE}" -eq 1 ]]; then
  # Most-upstream stages run last: every downstream verifier above has already consumed the
  # archived S20v2_gate20a2a / S20v4_gate20a2a_supplement certificates (whose SHA-256 digests,
  # including wall_seconds, are pinned downstream) before they are regenerated here.
  run_stage \
    "[Optional --with-surrogate 1/2] Running s20v4_gate20a2a_supplement.py (smooth-frame supplement, preserving S20v2_gate20a2a SHA-256 chain)..." \
    "s20v4_gate20a2a_supplement.py" \
    "S20v4_gate20a2a_supplement_certificate.json"

  run_stage \
    "[Optional --with-surrogate 2/2] Running s20v2_gate20a2a_certify_surrogate.py (Gate 20A-2A surrogate + exact sub-threshold corner basis, Amendment A1)..." \
    "s20v2_gate20a2a_certify_surrogate.py" \
    "S20v2_gate20a2a_surrogate_certificate.json"
fi

if [[ "${WITH_KELVIN}" -eq 1 ]]; then
  run_stage \
    "[Optional --with-kelvin] Running s19a_kelvin_exact_weierstrass_cert.py (curved BCC Kelvin cell area enclosure)..." \
    "s19a_kelvin_exact_weierstrass_cert.py" \
    "S19a_kelvin_weierstrass_cert.json"
fi

echo ""
echo "=== ALL REQUESTED PAPER 3 VERIFICATION CERTIFICATES REPRODUCED BIT-FOR-BIT ==="
