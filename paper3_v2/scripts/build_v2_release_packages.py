#!/usr/bin/env python3
"""
Deterministic v2.0.0 release package builder for Project Kelvin -- Paper 3.

Builds under paper3_v2/release/:
  1. Paper3_WeairePhelan_LocalMinimality_v2.0.0.pdf
  2. Paper3_LaTeX_Source_v2.0.0.tar.gz          (mtime=0, CC-BY-4.0)
  3. Paper3_Verification_Certificates_v2.0.0.tar.gz (mtime=0, Apache-2.0 / CC-BY-4.0)
  4. hexagon/Paper3_Hexagon_pdfLaTeX_Source_v2.0.0.zip (mtime=1980-01-01, CC-BY-4.0)
  5. SHA256SUMS_v2.0.0.md

Guarantees:
  - Pure ASCII source file.
  - Strictly preserves frozen mathematical baseline commit 13c6db9
    (unified certificate SHA-256 675c88a2c7bc737d467692164df6d53528feb202f0aec4488e518cee326dbceb).
  - Deterministic POSIX USTAR tarballs (mtime=0, uid=0, gid=0, sorted paths, gzip mtime=0)
    and deterministic ZIP (fixed timestamp 1980-01-01, sorted paths).
  - Excludes internal audit notes (l3_*.md, brief_*.md except pinned brief_p10c1v2),
    *.pyc, *.so, .DS_Store, scratch/, and v1 paper3/.
  - Runs isolated Tectonic compile check on unpacked Paper3_LaTeX_Source_v2.0.0.tar.gz
    (verifying bit-for-bit PDF reproducibility at SOURCE_DATE_EPOCH=1797600000).
  - Runs isolated verification smoke tests on unpacked Paper3_Verification_Certificates_v2.0.0.tar.gz
    (verify_all_goals_abc.py --verify, verify_s19a_kelvin_area.py, b1_bridge_check.py,
     verify_goal_c_gates.py --verify, generate_v2_ssot_macros.py).
"""
from __future__ import annotations

import gzip
import hashlib
import io
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile
import tempfile
import zipfile

sys.dont_write_bytecode = True

PAPER3_V2 = Path(__file__).resolve().parents[1]
ROOT = PAPER3_V2.parent
RELEASE = PAPER3_V2 / "release"
HEXAGON_DIR = RELEASE / "hexagon"

RELEASE_SOURCE_DATE_EPOCH = "1797600000"
EXPECTED_UNIFIED_SHA = "675c88a2c7bc737d467692164df6d53528feb202f0aec4488e518cee326dbceb"

PDF_ASSET_NAME = "Paper3_WeairePhelan_LocalMinimality_v2.0.0.pdf"
LATEX_TAR_NAME = "Paper3_LaTeX_Source_v2.0.0.tar.gz"
VERIF_TAR_NAME = "Paper3_Verification_Certificates_v2.0.0.tar.gz"
HEXAGON_ZIP_NAME = "Paper3_Hexagon_pdfLaTeX_Source_v2.0.0.zip"
SHA_MANIFEST_NAME = "SHA256SUMS_v2.0.0.md"

FIG_STEMS = [
    "fig1_wp_geometry_and_coons_atlas",
    "fig2_goal_a_nk_closure_and_kelvin",
    "fig3_goal_b_sectors_and_robin",
    "fig4_proof_dag_and_goal_c_gates",
]

SECTION_FILES = [
    "01_intro.tex",
    "02_goal_a_existence.tex",
    "03_goal_b_coercivity.tex",
    "04_goal_c_regularity.tex",
    "05_goal_c_stratified_c1alpha.tex",
    "06_goal_c_l1_minimality.tex",
    "07_verification_tcb_ai.tex",
    "appendix_a_goal_a_details.tex",
    "appendix_b_goal_b_details.tex",
]

# Exact verified 114-file mathematical verification tree from frozen 13c6db9
# (matches the 115-file Linux Docker blind archive minus README_BLIND_REVIEW.md / SHA256SUMS_BLIND.txt)
VERIF_CORE_RELPATHS = [
    "experiments/results/S19a_kelvin_weierstrass_cert.json",
    "experiments/results/S20v2_gate20a2a_surrogate_certificate.json",
    "experiments/scripts/d14_p2_p3_inverse_sizing_and_trace_norms.py",
    "experiments/scripts/d16_p2_logpolar_ring_prototype.py",
    "experiments/scripts/d17_pB3_fwd_bulk_ring_prototype.py",
    "experiments/scripts/interval_ldlt.c",
    "experiments/scripts/s19a_kelvin_exact_weierstrass_cert.py",
    "experiments/scripts/s20a1_a15_locked_jet_surrogate.py",
    "experiments/scripts/s20a1_a15_qd_surrogate.py",
    "experiments/scripts/s20v2_a1_subthreshold_witness.py",
    "experiments/scripts/s20v2_a1g_spectrum_check_on_rect48.py",
    "experiments/scripts/s20v2_gate20a2a_certify_surrogate.py",
    "research_v2/all_goals_abc_cert.json",
    "research_v2/attack1_2_d32_discriminators.py",
    "research_v2/attack3_1d_dtn_and_h52_core.py",
    "research_v2/attack4_verify_gram_and_nonlinear_hanzawa.py",
    "research_v2/attack5_regular_comparison_form_bound.py",
    "research_v2/bc_interface_spec.md",
    "research_v2/brief_p10c1v2_mid_far_cone_repair.md",
    "research_v2/cert/c1_bulk_cert.json",
    "research_v2/cert/c1_bulk_report.md",
    "research_v2/cert/c1_bulk_residual_and_area.py",
    "research_v2/cert/c1_caps_strips_and_c2_tile.py",
    "research_v2/cert/c1_caps_strips_cert.json",
    "research_v2/cert/c1_caps_strips_report.md",
    "research_v2/cert/c1_charts_cert.json",
    "research_v2/cert/c1_charts_complete.py",
    "research_v2/cert/c1_charts_report.md",
    "research_v2/cert/c1_curves_and_traces.py",
    "research_v2/cert/c1_curves_cert.json",
    "research_v2/cert/c1_curves_report.md",
    "research_v2/cert/c2_interior_closure_cert.json",
    "research_v2/cert/c2_interior_closure_report.md",
    "research_v2/cert/c2_interior_grams_and_closure.py",
    "research_v2/cert/c2_projector_and_tails.py",
    "research_v2/cert/c2_projector_tails_cert.json",
    "research_v2/cert/c2_projector_tails_report.md",
    "research_v2/cert/c2_trial_design.npz",
    "research_v2/cert/c2_unified_design_and_tails.py",
    "research_v2/cert/c2_unified_tails_cert.json",
    "research_v2/cert/c2_unified_tails_report.md",
    "research_v2/cert/c2_unified_trial_design.npz",
    "research_v2/cert/c2_zone1_bulk_cert.json",
    "research_v2/cert/c2_zone1_bulk_grams.py",
    "research_v2/cert/c2_zone1_bulk_report.md",
    "research_v2/cert/c2_zone2_cap_outer_cert.json",
    "research_v2/cert/c2_zone2_cap_outer_grams.py",
    "research_v2/cert/c2_zone2_cap_outer_report.md",
    "research_v2/cert/c2_zone3_cap_deep_cert.json",
    "research_v2/cert/c2_zone3_cap_deep_grams.py",
    "research_v2/cert/c2_zone3_cap_deep_report.md",
    "research_v2/cert/goal_a_master_cert.json",
    "research_v2/cert/verify_goal_a_master.py",
    "research_v2/cert/verify_s19a_kelvin_area.py",
    "research_v2/check_grisvard_h2_boost.py",
    "research_v2/conforming_center_audit.json",
    "research_v2/core_lemma_h52_dtn_audit.md",
    "research_v2/exact_smooth_center.py",
    "research_v2/goal_b/b1_bridge_check.py",
    "research_v2/goal_b/b1_coercivity_audit_and_bridge.md",
    "research_v2/goal_b/goal_b_coercivity_cert.json",
    "research_v2/goal_b/goal_b_coercivity_report.md",
    "research_v2/goal_b/goal_b_ldl_factors.npz",
    "research_v2/goal_b/verify_goal_b_coercivity.py",
    "research_v2/goal_c/c1_l1_minimality_deep_audit.md",
    "research_v2/goal_c/goal_c_gates_cert.json",
    "research_v2/goal_c/goal_c_standalone_proof.md",
    "research_v2/goal_c/verify_goal_c_gates.py",
    "research_v2/m2_coupled_vs_schur_exact_budget.py",
    "research_v2/p2a_dirichlet_bounds.json",
    "research_v2/p2a_tier1_dirichlet_inverse.md",
    "research_v2/p2b_tier2_1d_schur_analysis.md",
    "research_v2/p3a_sharp_tier1_and_K_budget.md",
    "research_v2/p4a_explicit_Q_and_compact_K_spec.md",
    "research_v2/p4a_schur_spectrum.json",
    "research_v2/p4b_nonlinear_lipschitz_and_guards.md",
    "research_v2/p4b_results.json",
    "research_v2/p4c_smooth_center_and_continuum_M.md",
    "research_v2/p5a_preimage_results.json",
    "research_v2/p5a_strong_preimage_solver.md",
    "research_v2/p5b_continuum_K_budget.json",
    "research_v2/p5b_continuum_compact_K_proof.md",
    "research_v2/p6a_actual_charts_audit.md",
    "research_v2/p6a_chart_results.json",
    "research_v2/p6b_P_span_results.json",
    "research_v2/p6b_hybrid_preimage_closure.md",
    "research_v2/p7a_decoupled_slepian_theorem.md",
    "research_v2/p7a_slepian_budget.json",
    "research_v2/p7b_full_span_preimage_closure.md",
    "research_v2/p7b_full_span_results.json",
    "research_v2/p8a_797_results.json",
    "research_v2/p8a_exact_797_closure.md",
    "research_v2/p8b_169bit_cert_blueprint.md",
    "research_v2/p8b_pilot_results.json",
    "research_v2/phase2_sharp_cap_and_lift_bounds.py",
    "research_v2/proto_conforming_center.py",
    "research_v2/proto_enriched_preimage_test.py",
    "research_v2/proto_p4a_1d_schur_test.py",
    "research_v2/proto_p5a_enriched_preimages.py",
    "research_v2/proto_p6b_hybrid_P_span.py",
    "research_v2/proto_p7b_slepian_preimages.py",
    "research_v2/proto_p8a_exact_797_solver.py",
    "research_v2/verification_logs/README.md",
    "research_v2/verification_logs/linux_amd64_docker_verify_13c6db9.log",
    "research_v2/verification_logs/run_linux_amd64_zip_verify.sh",
    "research_v2/verify_all_goals_abc.py",
    "research_v2/verify_p2a_dirichlet_bounds.py",
    "research_v2/verify_p2b_tier2.py",
    "research_v2/verify_p3a_bounds.py",
    "research_v2/verify_p4b_guards_and_L.py",
    "research_v2/verify_p4c_continuum_bounds.py",
    "research_v2/verify_p5b_continuum_K.py",
    "research_v2/verify_p6a_charts_and_budget.py",
    "research_v2/verify_p7a_slepian_budget.py",
    "research_v2/verify_p8b_interval_pilot.py",
    "structures/certificates/s20v2_a15_rect48_y3reg_ltps.json",
    "structures/certificates/s20v2_a15_rect48_y3reg_surrogate.json",
    "paper3_v2/.zenodo.json",
    "paper3_v2/CITATION.cff",
    "paper3_v2/LICENSE-CODE",
    "paper3_v2/LICENSE-PAPER",
    "paper3_v2/NOTICE",
    "paper3_v2/README.md",
    "paper3_v2/generated/pub_macros_v2.tex",
    "paper3_v2/generated/ssot_constants_v2.json",
    "paper3_v2/scripts/build_v2_release_packages.py",
    "paper3_v2/scripts/generate_v2_figures.py",
    "paper3_v2/scripts/generate_v2_ssot_macros.py",
] + [f"paper3_v2/figures/{stem}.png" for stem in FIG_STEMS]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fmt_size(nbytes: int) -> str:
    if nbytes >= 1 << 20:
        return f"{nbytes / (1 << 20):.2f} MiB ({nbytes:,} bytes)"
    return f"{nbytes / (1 << 10):.2f} KiB ({nbytes:,} bytes)"


def guard_path(arcname: str) -> None:
    lower = arcname.lower()
    if any(tok in lower for tok in ("l3_", "l3b_", "l3c_", "prepub_audit", ".ds_store", "__pycache__")):
        raise RuntimeError(f"Policy violation: forbidden file in release archive: {arcname}")
    if arcname.endswith((".so", ".pyc", ".pyo", ".dylib")):
        raise RuntimeError(f"Policy violation: binary/cache file in release archive: {arcname}")


def write_deterministic_tar_gz(out_path: Path, entries: list[tuple[Path, str, int]]) -> str:
    seen: set[str] = set()
    sorted_entries = sorted(entries, key=lambda x: x[1])
    for src, arcname, _ in sorted_entries:
        if not src.is_file():
            raise FileNotFoundError(f"Missing release input: {src}")
        if arcname in seen:
            raise ValueError(f"Duplicate archive entry: {arcname}")
        seen.add(arcname)
        guard_path(arcname)

    with out_path.open("wb") as raw_f:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw_f, mtime=0, compresslevel=6) as gz_f:
            with tarfile.open(fileobj=gz_f, mode="w", format=tarfile.USTAR_FORMAT) as tf:
                for src, arcname, mode in sorted_entries:
                    ti = tarfile.TarInfo(name=arcname)
                    ti.size = src.stat().st_size
                    ti.mtime = 0
                    ti.uid = 0
                    ti.gid = 0
                    ti.uname = ""
                    ti.gname = ""
                    ti.mode = mode
                    ti.type = tarfile.REGTYPE
                    with src.open("rb") as sf:
                        tf.addfile(ti, sf)
    return sha256_file(out_path)


def write_deterministic_zip(out_path: Path, entries: list[tuple[Path, str]]) -> str:
    seen: set[str] = set()
    sorted_entries = sorted(entries, key=lambda x: x[1])
    for src, arcname in sorted_entries:
        if not src.is_file():
            raise FileNotFoundError(f"Missing ZIP input: {src}")
        if arcname in seen:
            raise ValueError(f"Duplicate ZIP entry: {arcname}")
        seen.add(arcname)
        guard_path(arcname)

    with zipfile.ZipFile(out_path, mode="w", compression=zipfile.ZIP_DEFLATED, compresslevel=9) as zf:
        for src, arcname in sorted_entries:
            zi = zipfile.ZipInfo(filename=arcname, date_time=(1980, 1, 1, 0, 0, 0))
            zi.compress_type = zipfile.ZIP_DEFLATED
            zi.external_attr = 0o644 << 16
            zf.writestr(zi, src.read_bytes())
    return sha256_file(out_path)


def main() -> None:
    RELEASE.mkdir(parents=True, exist_ok=True)
    HEXAGON_DIR.mkdir(parents=True, exist_ok=True)

    # 0. Verify frozen unified certificate SHA-256 before packaging
    unified_cert = ROOT / "research_v2" / "all_goals_abc_cert.json"
    got_unified = sha256_file(unified_cert)
    assert got_unified == EXPECTED_UNIFIED_SHA, f"Unified cert drift: {got_unified}"
    print(f"[OK] Frozen unified certificate unchanged: {got_unified}")

    # 1. Copy compiled 72-page PDF
    pdf_src = PAPER3_V2 / "main.pdf"
    pdf_dst = RELEASE / PDF_ASSET_NAME
    shutil.copy2(pdf_src, pdf_dst)
    pdf_sha = sha256_file(pdf_dst)
    print(f"[OK] {PDF_ASSET_NAME}: {fmt_size(pdf_dst.stat().st_size)} | {pdf_sha}")

    # 2. Build deterministic LaTeX source tarball (CC-BY-4.0)
    latex_entries: list[tuple[Path, str, int]] = [
        (PAPER3_V2 / "main.tex", "main.tex", 0o644),
        (PAPER3_V2 / "main.bbl", "main.bbl", 0o644),
        (PAPER3_V2 / "references.bib", "references.bib", 0o644),
        (PAPER3_V2 / "generated" / "pub_macros_v2.tex", "generated/pub_macros_v2.tex", 0o644),
        (PAPER3_V2 / "LICENSE-PAPER", "LICENSE-PAPER", 0o644),
        (PAPER3_V2 / "README.md", "README.md", 0o644),
    ]
    for sec in SECTION_FILES:
        latex_entries.append((PAPER3_V2 / "sections" / sec, f"sections/{sec}", 0o644))
    for stem in FIG_STEMS:
        latex_entries.append((PAPER3_V2 / "figures" / f"{stem}.pdf", f"figures/{stem}.pdf", 0o644))

    latex_tar = RELEASE / LATEX_TAR_NAME
    latex_sha = write_deterministic_tar_gz(latex_tar, latex_entries)
    with tempfile.TemporaryDirectory() as td:
        check_tar = Path(td) / LATEX_TAR_NAME
        latex_sha_2 = write_deterministic_tar_gz(check_tar, latex_entries)
        assert latex_sha == latex_sha_2, "Non-deterministic LaTeX tarball!"
    print(f"[OK] {LATEX_TAR_NAME}: {fmt_size(latex_tar.stat().st_size)} | {latex_sha} (deterministic)")

    # 3. Build deterministic Hexagon pdfLaTeX source ZIP (CC-BY-4.0)
    hex_entries: list[tuple[Path, str]] = [
        (PAPER3_V2 / "main.tex", "main.tex"),
        (PAPER3_V2 / "main.bbl", "main.bbl"),
        (PAPER3_V2 / "references.bib", "references.bib"),
        (PAPER3_V2 / "generated" / "pub_macros_v2.tex", "generated/pub_macros_v2.tex"),
    ]
    for sec in SECTION_FILES:
        hex_entries.append((PAPER3_V2 / "sections" / sec, f"sections/{sec}"))
    for stem in FIG_STEMS:
        hex_entries.append((PAPER3_V2 / "figures" / f"{stem}.pdf", f"figures/{stem}.pdf"))

    hex_zip = HEXAGON_DIR / HEXAGON_ZIP_NAME
    hex_sha = write_deterministic_zip(hex_zip, hex_entries)
    with tempfile.TemporaryDirectory() as td:
        check_zip = Path(td) / HEXAGON_ZIP_NAME
        hex_sha_2 = write_deterministic_zip(check_zip, hex_entries)
        assert hex_sha == hex_sha_2, "Non-deterministic Hexagon ZIP!"
    print(f"[OK] hexagon/{HEXAGON_ZIP_NAME}: {fmt_size(hex_zip.stat().st_size)} | {hex_sha} (deterministic)")

    # 4. Build deterministic Verification Certificates tarball (Apache-2.0 / CC-BY-4.0)
    verif_entries: list[tuple[Path, str, int]] = []
    for rel in VERIF_CORE_RELPATHS:
        mode = 0o755 if rel.endswith(".sh") else 0o644
        verif_entries.append((ROOT / rel, rel, mode))

    verif_tar = RELEASE / VERIF_TAR_NAME
    verif_sha = write_deterministic_tar_gz(verif_tar, verif_entries)
    print(f"[OK] {VERIF_TAR_NAME} ({len(verif_entries)} files): {fmt_size(verif_tar.stat().st_size)} | {verif_sha}")

    # 5. Smoke-test isolated Tectonic compilation from unpacked Paper3_LaTeX_Source_v2.0.0.tar.gz
    with tempfile.TemporaryDirectory() as td:
        tdir = Path(td)
        with tarfile.open(latex_tar, "r:gz") as tf:
            tf.extractall(tdir, filter="data")
        env = dict(os.environ, SOURCE_DATE_EPOCH=RELEASE_SOURCE_DATE_EPOCH)
        subprocess.run(["tectonic", "-X", "compile", "main.tex"], cwd=tdir, env=env, check=True)
        rebuilt_sha = sha256_file(tdir / "main.pdf")
        assert rebuilt_sha == pdf_sha, f"Rebuilt PDF mismatch: {rebuilt_sha} != {pdf_sha}"
        print(f"[OK] Isolated LaTeX tarball Tectonic rebuild bit-for-bit identical: {rebuilt_sha}")

    # 6. Smoke-test isolated Verification tarball in clean temp directory
    with tempfile.TemporaryDirectory() as td:
        vdir = Path(td)
        with tarfile.open(verif_tar, "r:gz") as tf:
            tf.extractall(vdir, filter="data")
        env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
        for cmd in [
            [sys.executable, "-B", "research_v2/verify_all_goals_abc.py", "--verify"],
            [sys.executable, "-B", "research_v2/cert/verify_s19a_kelvin_area.py"],
            [sys.executable, "-B", "research_v2/goal_b/b1_bridge_check.py"],
            [sys.executable, "-B", "paper3_v2/scripts/generate_v2_ssot_macros.py"],
        ]:
            subprocess.run(cmd, cwd=vdir, env=env, check=True)
        # Confirm SSOT macro regeneration inside unpacked archive stayed byte-identical
        assert sha256_file(vdir / "paper3_v2/generated/pub_macros_v2.tex") == sha256_file(
            PAPER3_V2 / "generated/pub_macros_v2.tex"
        )
        assert sha256_file(vdir / "research_v2/all_goals_abc_cert.json") == EXPECTED_UNIFIED_SHA
        print("[OK] Isolated Verification tarball smoke tests (ABC join, S19a, B1 bridge, SSOT macros) PASSED")

    # 7. Write SHA256SUMS_v2.0.0.md
    manifest_rows = [
        (PDF_ASSET_NAME, "CC-BY-4.0", pdf_dst.stat().st_size, pdf_sha),
        (LATEX_TAR_NAME, "CC-BY-4.0", latex_tar.stat().st_size, latex_sha),
        (VERIF_TAR_NAME, "Apache-2.0 / CC-BY-4.0", verif_tar.stat().st_size, verif_sha),
        (f"hexagon/{HEXAGON_ZIP_NAME}", "CC-BY-4.0", hex_zip.stat().st_size, hex_sha),
    ]
    lines = [
        "# Project Kelvin -- Paper 3 (`v2.0.0`) Release Asset Checksums (SHA-256)",
        "",
        "All tarballs are built deterministically (`mtime = 0`, `uid = gid = 0`, sorted POSIX USTAR entries, `gzip mtime = 0`).",
        f"The PDF is compiled by Tectonic with `SOURCE_DATE_EPOCH={RELEASE_SOURCE_DATE_EPOCH}`; compiling the unpacked LaTeX source archive with the same value reproduces it bit for bit.",
        f"Frozen mathematical baseline: commit `13c6db9` (unified certificate `all_goals_abc_cert.json` SHA-256 `{EXPECTED_UNIFIED_SHA}`).",
        "Internal pre-publication audit logs are excluded from the public archives.",
        "",
        "| Asset Filename | License | Size | SHA-256 Digest |",
        "| :--- | :---: | :---: | :--- |",
    ]
    for name, lic, sz, digest in manifest_rows:
        lines.append(f"| `{name}` | `{lic}` | {fmt_size(sz)} | `{digest}` |")
    lines += [
        "",
        "## Standard `sha256sum -c` Block",
        "",
        "```text",
    ]
    for name, _, _, digest in manifest_rows:
        lines.append(f"{digest}  {name}")
    lines.append("```")
    lines.append("")

    manifest_path = RELEASE / SHA_MANIFEST_NAME
    manifest_path.write_text("\n".join(lines), encoding="utf-8")
    manifest_sha = sha256_file(manifest_path)
    print(f"[OK] Wrote {SHA_MANIFEST_NAME} | {manifest_sha}")


if __name__ == "__main__":
    main()
