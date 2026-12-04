#!/usr/bin/env python3
"""
Deterministic bundler for Project Kelvin Paper 1 release & submission packages.

Builds and verifies five clean, self-contained archives under paper/release/:
  1. hexagon_submission.zip      - LaTeX source + PDF figures ONLY (ZERO Lean/Python code per Hexagon policy)
  2. arxiv_submission.tar.gz     - POSIX tar.gz for arXiv AutoTeX (main.tex, main.bbl, figures/fig1..4.pdf)
  3. overleaf_project.zip        - Full Overleaf-ready source (main.tex, references.bib, main.bbl, figures/*.pdf)
  4. journal_submission.zip      - Manuscript source + compiled main.pdf + figures + cover letter guide
  5. zenodo_paper1_package.zip   - Complete frozen Paper 1 archival package (paper, Lean v4.36.0 Palomar suite,
                                   all 6 pure-rational PL certificates, .fe files, certifier script, V1-V4A audits)

Also verifies:
  - paper/scripts/verify_paper.py passes with 0 errors
  - ARXIV_METADATA.txt plain-TeX abstract is strictly <= 1,920 characters
  - hexagon_submission.zip contains ZERO .lean/.py files and is well below 100 MiB
  - Both arxiv_submission.tar.gz and hexagon_submission.zip compile cleanly in isolated /tmp sandboxes via tectonic
"""

from __future__ import annotations

import gzip
import hashlib
import shutil
import subprocess
import sys
import tarfile
import tempfile
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PAPER = ROOT / "paper"
RELEASE = PAPER / "release"
FIGS = PAPER / "figures"

FIXED_ZIP_TIME = (2026, 12, 3, 0, 0, 0)
FIG_PDFS = [
    "fig1_area_comparison.pdf",
    "fig2_n12_structure_and_cells.pdf",
    "fig3_rational_cert_and_convergence.pdf",
    "fig4_s9a_laguerre_landscape.pdf",
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def add_to_zip(zf: zipfile.ZipFile, src: Path, arcname: str) -> None:
    zi = zipfile.ZipInfo(arcname, date_time=FIXED_ZIP_TIME)
    zi.compress_type = zipfile.ZIP_DEFLATED
    zi.external_attr = 0o644 << 16
    zf.writestr(zi, src.read_bytes())


def add_to_tar(tf: tarfile.TarFile, src: Path, arcname: str) -> None:
    ti = tf.gettarinfo(str(src), arcname=arcname)
    ti.uid = 0
    ti.gid = 0
    ti.uname = ""
    ti.gname = ""
    ti.mtime = 1796256000  # 2026-12-03T00:00:00Z
    ti.mode = 0o644
    with src.open("rb") as f:
        tf.addfile(ti, f)


def check_arxiv_abstract_len() -> int:
    meta = (RELEASE / "ARXIV_METADATA.txt").read_text(encoding="utf-8")
    marker = "## Abstract (arXiv Web Form"
    idx = meta.index(marker)
    lines = meta[idx:].splitlines()
    abstract = "\n".join(lines[1:]).strip()
    n = len(abstract)
    if n > 1920:
        raise RuntimeError(f"arXiv abstract exceeds 1,920 chars: {n}")
    return n


def verify_isolated_tectonic_compile(archive: Path) -> None:
    if shutil.which("tectonic") is None:
        print(f"  [WARN] tectonic not found; skipping isolated compile test for {archive.name}")
        return
    with tempfile.TemporaryDirectory() as td:
        tdp = Path(td)
        if archive.suffix == ".zip":
            with zipfile.ZipFile(archive, "r") as zf:
                zf.extractall(tdp)
        else:
            with tarfile.open(archive, "r:gz") as tf:
                tf.extractall(tdp)
        # Remove any pre-existing main.pdf inside sandbox before compile test
        pdf = tdp / "main.pdf"
        if pdf.exists():
            pdf.unlink()
        proc = subprocess.run(
            ["tectonic", "main.tex"],
            cwd=tdp,
            capture_output=True,
            text=True,
        )
        if proc.returncode != 0 or not pdf.exists() or pdf.stat().st_size < 50_000:
            raise RuntimeError(
                f"Isolated Tectonic compile FAILED for {archive.name}:\n{proc.stdout[-1200:]}\n{proc.stderr[-1200:]}"
            )
    print(f"  [OK] Isolated Tectonic compile passed: {archive.name}")


def main() -> None:
    RELEASE.mkdir(parents=True, exist_ok=True)

    # 1. Run verify_paper.py
    subprocess.run([sys.executable, str(PAPER / "scripts" / "verify_paper.py")], check=True)

    # 2. Check core paper artifacts exist
    req = [PAPER / "main.tex", PAPER / "main.bbl", PAPER / "main.pdf", PAPER / "references.bib"]
    req += [FIGS / f for f in FIG_PDFS]
    for p in req:
        if not p.exists():
            raise FileNotFoundError(f"Missing required artifact: {p}")

    # 3. Check arXiv abstract <= 1920 chars
    abs_len = check_arxiv_abstract_len()
    print(f"[OK] arXiv abstract length: {abs_len} / 1920 chars")

    # 4. Build hexagon_submission.zip (LaTeX + figures ONLY, ZERO Lean/Python code)
    hex_zip = RELEASE / "hexagon_submission.zip"
    with zipfile.ZipFile(hex_zip, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        add_to_zip(zf, PAPER / "main.tex", "main.tex")
        add_to_zip(zf, PAPER / "main.bbl", "main.bbl")
        add_to_zip(zf, PAPER / "references.bib", "references.bib")
        for f in FIG_PDFS:
            add_to_zip(zf, FIGS / f, f"figures/{f}")
    # Audit Hexagon policy: zero .lean/.py files and < 100 MiB
    with zipfile.ZipFile(hex_zip, "r") as zf:
        names = zf.namelist()
        bad = [n for n in names if n.endswith((".lean", ".py", ".c", ".so"))]
        if bad:
            raise RuntimeError(f"Hexagon policy violation: code files inside ZIP: {bad}")
    assert hex_zip.stat().st_size < 100 * 1024 * 1024

    # 5. Build arxiv_submission.tar.gz (POSIX tar: main.tex, main.bbl, figures/fig1..4.pdf)
    arxiv_tar = RELEASE / "arxiv_submission.tar.gz"
    with arxiv_tar.open("wb") as raw_f:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw_f, mtime=1735689600) as gz_f:
            with tarfile.open(fileobj=gz_f, mode="w", format=tarfile.USTAR_FORMAT) as tf:
                add_to_tar(tf, PAPER / "main.tex", "main.tex")
                add_to_tar(tf, PAPER / "main.bbl", "main.bbl")
                for f in FIG_PDFS:
                    add_to_tar(tf, FIGS / f, f"figures/{f}")

    # 6. Build overleaf_project.zip
    ol_zip = RELEASE / "overleaf_project.zip"
    with zipfile.ZipFile(ol_zip, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        add_to_zip(zf, PAPER / "main.tex", "main.tex")
        add_to_zip(zf, PAPER / "references.bib", "references.bib")
        add_to_zip(zf, PAPER / "main.bbl", "main.bbl")
        for f in FIG_PDFS:
            add_to_zip(zf, FIGS / f, f"figures/{f}")

    # 7. Build journal_submission.zip
    j_zip = RELEASE / "journal_submission.zip"
    with zipfile.ZipFile(j_zip, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        add_to_zip(zf, PAPER / "main.tex", "main.tex")
        add_to_zip(zf, PAPER / "main.pdf", "main.pdf")
        add_to_zip(zf, PAPER / "references.bib", "references.bib")
        add_to_zip(zf, PAPER / "main.bbl", "main.bbl")
        add_to_zip(zf, RELEASE / "JOURNAL_SUBMISSION_GUIDE.md", "JOURNAL_SUBMISSION_GUIDE.md")
        for f in FIG_PDFS:
            add_to_zip(zf, FIGS / f, f"figures/{f}")

    # 8. Build zenodo_paper1_package.zip (Frozen Cycle 3A Paper 1 archival package — ZERO Cycle 3B files!)
    zen_zip = RELEASE / "zenodo_paper1_package.zip"
    zen_files: list[tuple[Path, str]] = [
        (ROOT / "LICENSE", "LICENSE"),
        (ROOT / "CITATION.cff", "CITATION.cff"),
        (ROOT / ".zenodo.json", ".zenodo.json"),
        (ROOT / "README.md", "README.md"),
        (ROOT / "lean-toolchain", "lean-toolchain"),
        (ROOT / "lakefile.toml", "lakefile.toml"),
        (ROOT / "lake-manifest.json", "lake-manifest.json"),
        (ROOT / "Challenge.lean", "Challenge.lean"),
        (ROOT / "Solution.lean", "Solution.lean"),
        (ROOT / "comparator.json", "comparator.json"),
        (ROOT / "formalization.yaml", "formalization.yaml"),
        (ROOT / "KelvinFoam.lean", "KelvinFoam.lean"),
        (ROOT / "KelvinFoam" / "Z13Unique.lean", "KelvinFoam/Z13Unique.lean"),
        (ROOT / "KelvinFoam" / "Z13Halo.lean", "KelvinFoam/Z13Halo.lean"),
        (PAPER / "main.pdf", "paper/main.pdf"),
        (PAPER / "main.tex", "paper/main.tex"),
        (PAPER / "main.bbl", "paper/main.bbl"),
        (PAPER / "references.bib", "paper/references.bib"),
        (PAPER / "README.md", "paper/README.md"),
        (PAPER / "scripts" / "generate_figures.py", "paper/scripts/generate_figures.py"),
        (PAPER / "scripts" / "verify_paper.py", "paper/scripts/verify_paper.py"),
        (RELEASE / "HEXAGON_AI_DISCLOSURE.md", "paper/AI_DISCLOSURE.md"),
        (ROOT / "structures" / "baselines" / "twointor.fe", "structures/baselines/twointor.fe"),
        (ROOT / "structures" / "baselines" / "phelanc.fe", "structures/baselines/phelanc.fe"),
        (ROOT / "structures" / "candidates" / "s10_N12_f13_0_stressfree.fe", "structures/candidates/s10_N12_f13_0_stressfree.fe"),
        (ROOT / "structures" / "candidates" / "s6_P42a_curvedopt.fe", "structures/candidates/s6_P42a_curvedopt.fe"),
        (ROOT / "experiments" / "scripts" / "certify_rational_pl_foam.py", "experiments/scripts/certify_rational_pl_foam.py"),
        (ROOT / "experiments" / "scripts" / "verify_mesh_geometry.py", "experiments/scripts/verify_mesh_geometry.py"),
        (ROOT / "experiments" / "results" / "S1_baselines_results.json", "experiments/results/S1_baselines_results.json"),
        (ROOT / "experiments" / "results" / "S10_part1_stressfree_n12_results.json", "experiments/results/S10_part1_stressfree_n12_results.json"),
        (ROOT / "experiments" / "results" / "S10_part2_rational_certificates.json", "experiments/results/S10_part2_rational_certificates.json"),
        (ROOT / "experiments" / "results" / "S8A_lean4_and_z12_z14_audit.json", "experiments/results/S8A_lean4_and_z12_z14_audit.json"),
        (ROOT / "experiments" / "results" / "S9A_audited_N12_to_16_results.json", "experiments/results/S9A_audited_N12_to_16_results.json"),
        (ROOT / "experiments" / "results" / "S9A_persisted_N12_to_16_basins.json", "experiments/results/S9A_persisted_N12_to_16_basins.json"),
        (ROOT / "experiments" / "results" / "S6_p42a_and_curved_search_results.json", "experiments/results/S6_p42a_and_curved_search_results.json"),
        (ROOT / "experiments" / "results" / "S6_surrogate_calibration.json", "experiments/results/S6_surrogate_calibration.json"),
        (ROOT / "docs" / "verifications" / "V1_baselines_audit.md", "docs/verifications/V1_baselines_audit.md"),
        (ROOT / "docs" / "verifications" / "V2_cycle1_experiments_audit.md", "docs/verifications/V2_cycle1_experiments_audit.md"),
        (ROOT / "docs" / "verifications" / "V3_cycle2_experiments_audit.md", "docs/verifications/V3_cycle2_experiments_audit.md"),
        (ROOT / "docs" / "verifications" / "V4A_cycle3a_audit.md", "docs/verifications/V4A_cycle3a_audit.md"),
    ]
    for f in FIG_PDFS:
        zen_files.append((FIGS / f, f"paper/figures/{f}"))
    for cert in sorted((ROOT / "structures" / "certificates").glob("*.json.gz")):
        zen_files.append((cert, f"structures/certificates/{cert.name}"))

    with zipfile.ZipFile(zen_zip, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for src, arc in zen_files:
            if not src.exists():
                raise FileNotFoundError(f"Missing Zenodo file: {src}")
            add_to_zip(zf, src, arc)

    # 9. Isolated Tectonic compile smoke test on BOTH hexagon_submission.zip and arxiv_submission.tar.gz
    verify_isolated_tectonic_compile(hex_zip)
    verify_isolated_tectonic_compile(arxiv_tar)

    # 10. Print manifest with sizes & SHA-256
    print("\n=== BUILT RELEASE ARCHIVES ===")
    manifest_lines = ["# Release Archive Checksums (SHA-256)\n"]
    for p in [hex_zip, arxiv_tar, ol_zip, j_zip, zen_zip]:
        digest = sha256_file(p)
        sz_mb = p.stat().st_size / (1024 * 1024)
        print(f"  {p.name:30s}  {sz_mb:6.2f} MiB  sha256={digest}")
        manifest_lines.append(f"- `{p.name}` ({sz_mb:.2f} MiB): `{digest}`")
    (RELEASE / "SHA256SUMS.md").write_text("\n".join(manifest_lines) + "\n", encoding="utf-8")
    print("Wrote paper/release/SHA256SUMS.md")


if __name__ == "__main__":
    main()
