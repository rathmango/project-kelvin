# Cross-Platform Verification Logs — Mathematical Freeze `13c6db9`

This directory preserves the verbatim container verification record for the frozen mathematical baseline of **Project Kelvin — Paper 3 (v2.0.0)**.

## Mathematical Freeze Anchor

- **Branch:** `paper3/v2.0.0-draft`
- **Frozen mathematical commit:** `13c6db9` (local tag: `freeze/paper3-v2-math-13c6db9`)
- **Upstream research baseline:** `fca105b` (`research/wp-existence-reboot-20261216`)
- **Unified Goals A + B + C certificate (`research_v2/all_goals_abc_cert.json`) SHA-256:**
  `675c88a2c7bc737d467692164df6d53528feb202f0aec4488e518cee326dbceb`
- **Goal A master certificate (`research_v2/cert/goal_a_master_cert.json`) SHA-256:**
  `59c582ade66146af21d4ea6a1eca35ae924e2559ab93f3329c65829ce7d54f79`
- **Goal B coercivity certificate (`research_v2/goal_b/goal_b_coercivity_cert.json`) SHA-256:**
  `1a70abe424ed1fc6c62d67a3ddcd033a5ab9e1552e4cf2f7859cec071e2584bc`
- **Goal B LDL^T witness (`research_v2/goal_b/goal_b_ldl_factors.npz`) SHA-256:**
  `93a96b7ba26f2488ff862c06b8dde923885376bd4fb159e6d0f77514f9fe1e45`
- **Goal C gates certificate (`research_v2/goal_c/goal_c_gates_cert.json`) SHA-256:**
  `340c92675e8a17471e6eb02b2dd8984261f94735734bae57a2f8be08ba70cea8`

## Preserved Files

| File | SHA-256 | Description |
|---|---|---|
| `linux_amd64_docker_verify_13c6db9.log` | `93129059f4972d1bacf48e9b023b871f8a25717dd0b5097193f903447d6d7141` | Verbatim stdout/stderr log of the full `linux/amd64` container replay on the unmodified `13c6db9` distribution ZIPs |
| `run_linux_amd64_zip_verify.sh` | `5d4fe2006e51b29c6c27f773b60f67db8417ac588b3ec29320aeb048e3d4296b` | Exact bash script executed inside the `linux/amd64` container |

## Docker `linux/amd64` Execution Environment

- **Container platform:** `--platform linux/amd64` (`colima 0.10.3` / `lima 2.3.1` with Rosetta 2 x86-64 emulation on Apple Silicon host)
- **Base image:** `python:3.12-slim` (image digest `sha256:d348349087e79cfc52b4a3eda389c62ff9cee8f71f01cafb9e0f4e3e7eb70c14`)
- **Kernel:** `Linux 6.8.0-117-generic #117-Ubuntu SMP PREEMPT_DYNAMIC x86_64 GNU/Linux`
- **Operating system:** `Debian GNU/Linux 13 (trixie)`
- **C library:** `Debian GLIBC 2.41-12+deb13u6 (2.41)`
- **Python & packages:** `Python 3.12.16`, `python-flint 0.9.0`, `numpy 2.5.5`, `mpmath 1.3.0`, `sympy 1.14.0`
- **Isolation:** Distribution ZIPs mounted read-only (`/zips:ro`), `HOME=/empty_home` (verified completely empty after completion), `PYTHONDONTWRITEBYTECODE=1`, assertions enabled (and `-O` explicitly verified rejected)

## Verified Distribution Archives (`13c6db9`)

- `kelvin_paper3_v2_portable_blind_review.zip` — SHA-256 `4ff43b3cf589c6edfb8a9289f94ed2018668f15108a3ac81720a3c8a27e3b0e4` (115 files, `SHA256SUMS_BLIND.txt: ALL OK` before and after replay)
- `kelvin_paper3_v2_manuscript_and_latex.zip` — SHA-256 `7649e8243d30eae405050823764708074d1b50082e0ebef7544409405e6ddd0e` (16 files, `SHA256SUMS_MANUSCRIPT.txt: ALL OK`)

## Summary of Passed Checks (`exit 0`)

1. `SHA256SUMS_BLIND.txt` and `SHA256SUMS_MANUSCRIPT.txt` verified before replay.
2. `research_v2/verify_all_goals_abc.py --verify` — byte-identical (`675c88a2...`).
3. `paper3_v2/scripts/generate_v2_ssot_macros.py` — 70 macros (`pub_macros_v2.tex`) and `ssot_constants_v2.json` byte-identical.
4. `research_v2/cert/verify_goal_a_master.py --workers 8 --verify` — byte-identical (`59c582ad...`).
5. `research_v2/cert/verify_s19a_kelvin_area.py` — Gate 19A-1 verified (`S_cell_iv = [5.30627602005238312389915, 5.30627602005680429263751]`).
6. `research_v2/goal_c/verify_goal_c_gates.py --verify` (415 strict comparisons, byte-identical `340c9267...`) and `--negative-tests` (22/22 mutations rejected).
7. `research_v2/goal_b/b1_bridge_check.py` (exit 0), `verify_goal_b_coercivity.py --negative-tests` (6/6 mutations rejected), and `-O` assertion guard verified.
8. `research_v2/goal_b/verify_goal_b_coercivity.py --verify --workers 8` — full 224-bit Arb containment across all 5,384 C1 panels, 1,200 cells, 2,400 triangles, 128 Robin segments, and 32,776,692 exact integer LDL^T products passed (`real 8m44.066s`, `user 68m49.414s`, `sys 0m1.711s`).
9. `/empty_home` confirmed empty and `SHA256SUMS_BLIND.txt` confirmed unmodified after replay.

## Replay Command (from repository root with Docker installed)

```bash
docker run --rm --platform linux/amd64 \
  -v "$PWD/exports/chatgpt_review_v2_portable:/zips:ro" \
  -v "$PWD/research_v2/verification_logs/run_linux_amd64_zip_verify.sh:/run_verify.sh:ro" \
  python:3.12-slim \
  bash /run_verify.sh
```

Note: The optional extended Goal A `--deep` replay (`verify_goal_a_master.py --deep`) still invokes a macOS dynamic library helper in Zone 1 and was not re-run inside Linux.
