#!/usr/bin/env bash
set -euo pipefail

echo "=== 1. CONTAINER ENVIRONMENT ==="
uname -a
cat /etc/os-release | grep -E '^(PRETTY_NAME|VERSION_ID)='
python3 --version
ldd --version | sed -n '1p'

echo "=== 2. INSTALL PYTHON DEPENDENCIES ==="
pip install --no-cache-dir --quiet python-flint==0.9.0 numpy mpmath sympy
python3 -c 'import platform, flint, numpy, mpmath, sympy; print("platform:", platform.system(), platform.machine(), "python:", platform.python_version(), "flint:", flint.__version__, "numpy:", numpy.__version__, "mpmath:", mpmath.__version__, "sympy:", sympy.__version__)'

echo "=== 3. VERIFY MOUNTED DISTRIBUTION ZIPS ==="
sha256sum /zips/kelvin_paper3_v2_portable_blind_review.zip /zips/kelvin_paper3_v2_manuscript_and_latex.zip

mkdir -p /work /empty_home
python3 -c '
import zipfile
for name in ("kelvin_paper3_v2_portable_blind_review.zip", "kelvin_paper3_v2_manuscript_and_latex.zip"):
    with zipfile.ZipFile("/zips/" + name) as zf:
        zf.extractall("/work")
print("Unpacked ZIP 1 + ZIP 2 into /work")
'

cd /work
echo "=== 4. VERIFY MANIFESTS ==="
sha256sum -c SHA256SUMS_BLIND.txt > /dev/null && echo "SHA256SUMS_BLIND.txt: ALL OK"
sha256sum -c SHA256SUMS_MANUSCRIPT.txt > /dev/null && echo "SHA256SUMS_MANUSCRIPT.txt: ALL OK"

export HOME=/empty_home
export PYTHONDONTWRITEBYTECODE=1

echo "=== 5. UNIFIED JOIN & SSOT MACROS ==="
python3 -B research_v2/verify_all_goals_abc.py --verify
cp paper3_v2/generated/pub_macros_v2.tex /tmp/orig_macros.tex
cp paper3_v2/generated/ssot_constants_v2.json /tmp/orig_ssot.json
python3 -B paper3_v2/scripts/generate_v2_ssot_macros.py
cmp -s /tmp/orig_macros.tex paper3_v2/generated/pub_macros_v2.tex && echo "pub_macros_v2.tex byte-identical: OK"
cmp -s /tmp/orig_ssot.json paper3_v2/generated/ssot_constants_v2.json && echo "ssot_constants_v2.json byte-identical: OK"

echo "=== 6. GOAL A MASTER & S19a KELVIN AREA ==="
python3 -B research_v2/cert/verify_goal_a_master.py --workers 8 --verify
python3 -B research_v2/cert/verify_s19a_kelvin_area.py

echo "=== 7. GOAL C GATES & NEGATIVE TESTS ==="
python3 -B research_v2/goal_c/verify_goal_c_gates.py --verify
python3 -B research_v2/goal_c/verify_goal_c_gates.py --negative-tests

echo "=== 8. GOAL B BRIDGE, FULL --verify, --negative-tests, AND -O GUARD ==="
python3 -B research_v2/goal_b/b1_bridge_check.py > /dev/null && echo "b1_bridge_check.py: exit 0"
python3 -B research_v2/goal_b/verify_goal_b_coercivity.py --negative-tests
if python3 -B -O research_v2/goal_b/verify_goal_b_coercivity.py --verify 2>/dev/null; then
  echo "ERROR: -O was not rejected!" >&2
  exit 1
else
  echo "Goal B -O guard rejected: OK"
fi
time python3 -B research_v2/goal_b/verify_goal_b_coercivity.py --verify --workers 8

echo "=== 9. VERIFY CLEAN EMPTY HOME & UNMODIFIED ARCHIVE FILES ==="
test -z "$(ls -A /empty_home)" && echo "/empty_home completely untouched: OK"
sha256sum -c SHA256SUMS_BLIND.txt > /dev/null && echo "Post-run SHA256SUMS_BLIND.txt: ALL OK"
echo "=== ALL LINUX/AMD64 CHECKS PASSED ==="
