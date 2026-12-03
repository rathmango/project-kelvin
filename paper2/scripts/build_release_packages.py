#!/usr/bin/env python3
"""
Deterministic bundler for Project Kelvin Paper 2 & Group 4 Archival Note release packages.

Builds and verifies:
  Paper 2 (paper2/release/):
    1. hexagon_submission.zip      - LaTeX source + 3 PDF figures ONLY (ZERO Lean/Python/C code)
    2. arxiv_submission.tar.gz     - POSIX tar.gz for arXiv AutoTeX (main.tex, main.bbl, figures/fig1..3.pdf)
    3. overleaf_project.zip        - Overleaf-ready source (main.tex, references.bib, main.bbl, figures/fig1..3.pdf)
    4. journal_submission.zip      - Manuscript source + compiled main.pdf + figures + cover letter guide
    5. zenodo_paper2_package.zip   - Complete Paper 2 archival package (paper2/, formalization_a15/,
                                     exact S15 Part A/B + S14 + S8B JSONs & verifiers, audited .fe/.dmp,
                                     V4B/V5/V6 & Palomar preflight audit logs)
  Group 4 Technical Note (paper2_note/release/):
    6. zenodo_group4_note_package.zip - Standalone Group 4 archival package (paper2_note/, S13/S9B/S16
                                        JSONs, s9b_N56_primitive.fe, V4B/V5/V6 audits)

Also verifies:
  - paper2/scripts/verify_paper2.py passes with 0 errors
  - paper2/release/ARXIV_METADATA.txt plain-TeX abstract is strictly <= 1,920 characters
  - paper2/release/hexagon_submission.zip contains ZERO .lean/.py/.c/.so files
  - Isolated Tectonic compile smoke tests pass on hexagon_submission.zip, arxiv_submission.tar.gz,
    and paper2_note/main.tex
"""
from __future__ import annotations

import hashlib
import shutil
import subprocess
import sys
import tarfile
import tempfile
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PAPER2 = ROOT / "paper2"
RELEASE = PAPER2 / "release"
FIGS = PAPER2 / "figures"

NOTE = ROOT / "paper2_note"
NOTE_RELEASE = NOTE / "release"

FIXED_ZIP_TIME = (2026, 12, 3, 0, 0, 0)
FIG_PDFS = [
    "fig1_a15_level5_spectrum.pdf",
    "fig2_a15_rigidity_bieberbach.pdf",
    "fig3_s15_point_defects.pdf",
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
    ti.mtime = 1796256000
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
        raise RuntimeError(f"Paper 2 arXiv abstract exceeds 1,920 chars: {n}")
    return n


def verify_isolated_tectonic_compile(archive: Path) -> None:
    tectonic = shutil.which("tectonic") or "/opt/homebrew/bin/tectonic"
    if not Path(tectonic).exists():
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
        pdf = tdp / "main.pdf"
        if pdf.exists():
            pdf.unlink()
        proc = subprocess.run([tectonic, "main.tex"], cwd=tdp, capture_output=True, text=True)
        if proc.returncode != 0 or not pdf.exists() or pdf.stat().st_size < 50_000:
            raise RuntimeError(
                f"Isolated Tectonic compile FAILED for {archive.name}:\n{proc.stdout[-1200:]}\n{proc.stderr[-1200:]}"
            )
    print(f"  [OK] Isolated Tectonic compile passed: {archive.name}")


def build_paper2() -> None:
    RELEASE.mkdir(parents=True, exist_ok=True)
    subprocess.run([sys.executable, str(PAPER2 / "scripts" / "verify_paper2.py")], check=True)

    req = [PAPER2 / "main.tex", PAPER2 / "main.bbl", PAPER2 / "main.pdf", PAPER2 / "references.bib"]
    req += [FIGS / f for f in FIG_PDFS]
    for p in req:
        if not p.exists():
            raise FileNotFoundError(f"Missing required Paper 2 artifact: {p}")

    abs_len = check_arxiv_abstract_len()
    print(f"[OK] Paper 2 arXiv abstract length: {abs_len} / 1920 chars")

    # 1. hexagon_submission.zip (ZERO code)
    hex_zip = RELEASE / "hexagon_submission.zip"
    with zipfile.ZipFile(hex_zip, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        add_to_zip(zf, PAPER2 / "main.tex", "main.tex")
        add_to_zip(zf, PAPER2 / "main.bbl", "main.bbl")
        add_to_zip(zf, PAPER2 / "references.bib", "references.bib")
        for f in FIG_PDFS:
            add_to_zip(zf, FIGS / f, f"figures/{f}")
    with zipfile.ZipFile(hex_zip, "r") as zf:
        bad = [n for n in zf.namelist() if n.endswith((".lean", ".py", ".c", ".so"))]
        if bad:
            raise RuntimeError(f"Hexagon policy violation: code files inside ZIP: {bad}")
    assert hex_zip.stat().st_size < 100 * 1024 * 1024

    # 2. arxiv_submission.tar.gz
    arxiv_tar = RELEASE / "arxiv_submission.tar.gz"
    with tarfile.open(arxiv_tar, "w:gz", format=tarfile.USTAR_FORMAT) as tf:
        add_to_tar(tf, PAPER2 / "main.tex", "main.tex")
        add_to_tar(tf, PAPER2 / "main.bbl", "main.bbl")
        for f in FIG_PDFS:
            add_to_tar(tf, FIGS / f, f"figures/{f}")

    # 3. overleaf_project.zip
    ol_zip = RELEASE / "overleaf_project.zip"
    with zipfile.ZipFile(ol_zip, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        add_to_zip(zf, PAPER2 / "main.tex", "main.tex")
        add_to_zip(zf, PAPER2 / "references.bib", "references.bib")
        add_to_zip(zf, PAPER2 / "main.bbl", "main.bbl")
        for f in FIG_PDFS:
            add_to_zip(zf, FIGS / f, f"figures/{f}")

    # 4. journal_submission.zip
    j_zip = RELEASE / "journal_submission.zip"
    with zipfile.ZipFile(j_zip, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        add_to_zip(zf, PAPER2 / "main.tex", "main.tex")
        add_to_zip(zf, PAPER2 / "main.pdf", "main.pdf")
        add_to_zip(zf, PAPER2 / "references.bib", "references.bib")
        add_to_zip(zf, PAPER2 / "main.bbl", "main.bbl")
        add_to_zip(zf, RELEASE / "JOURNAL_SUBMISSION_GUIDE.md", "JOURNAL_SUBMISSION_GUIDE.md")
        for f in FIG_PDFS:
            add_to_zip(zf, FIGS / f, f"figures/{f}")

    # 5. zenodo_paper2_package.zip
    zen_zip = RELEASE / "zenodo_paper2_package.zip"
    zen_files: list[tuple[Path, str]] = [
        (ROOT / "LICENSE", "LICENSE"),
        (PAPER2 / "CITATION.cff", "CITATION.cff"),
        (PAPER2 / ".zenodo.json", ".zenodo.json"),
        (PAPER2 / "README.md", "paper2/README.md"),
        (PAPER2 / "main.pdf", "paper2/main.pdf"),
        (PAPER2 / "main.tex", "paper2/main.tex"),
        (PAPER2 / "main.bbl", "paper2/main.bbl"),
        (PAPER2 / "references.bib", "paper2/references.bib"),
        (PAPER2 / "scripts" / "generate_figures.py", "paper2/scripts/generate_figures.py"),
        (PAPER2 / "scripts" / "verify_paper2.py", "paper2/scripts/verify_paper2.py"),
        (RELEASE / "HEXAGON_AI_DISCLOSURE.md", "paper2/AI_DISCLOSURE.md"),
        # Isolated Lean 4 formalization_a15/
        (ROOT / "formalization_a15" / "README.md", "formalization_a15/README.md"),
        (ROOT / "formalization_a15" / "lean-toolchain", "formalization_a15/lean-toolchain"),
        (ROOT / "formalization_a15" / "lakefile.toml", "formalization_a15/lakefile.toml"),
        (ROOT / "formalization_a15" / "lake-manifest.json", "formalization_a15/lake-manifest.json"),
        (ROOT / "formalization_a15" / "Challenge.lean", "formalization_a15/Challenge.lean"),
        (ROOT / "formalization_a15" / "Solution.lean", "formalization_a15/Solution.lean"),
        (ROOT / "formalization_a15" / "comparator.json", "formalization_a15/comparator.json"),
        (ROOT / "formalization_a15" / "formalization.yaml", "formalization_a15/formalization.yaml"),
        (ROOT / "formalization_a15" / "KelvinA15.lean", "formalization_a15/KelvinA15.lean"),
        (ROOT / "formalization_a15" / "KelvinA15" / "A15NoZ12Z12Rigidity.lean", "formalization_a15/KelvinA15/A15NoZ12Z12Rigidity.lean"),
        (ROOT / "formalization_a15" / "KelvinA15" / "A15UniversalCoverData.lean", "formalization_a15/KelvinA15/A15UniversalCoverData.lean"),
        (ROOT / "formalization_a15" / "KelvinA15" / "A15UniversalCover.lean", "formalization_a15/KelvinA15/A15UniversalCover.lean"),
        (ROOT / "formalization_a15" / "KelvinA15" / "A15UniversalCoverTheorem.lean", "formalization_a15/KelvinA15/A15UniversalCoverTheorem.lean"),
        (ROOT / "formalization_a15" / "KelvinA15" / "A15Bridge.lean", "formalization_a15/KelvinA15/A15Bridge.lean"),
        # Exact rational certifier & core JSONs
        (ROOT / "experiments" / "scripts" / "verify_s15_rational_ldl.py", "experiments/scripts/verify_s15_rational_ldl.py"),
        (ROOT / "experiments" / "results" / "S15_partA_a15_level5_cert.json", "experiments/results/S15_partA_a15_level5_cert.json"),
        (ROOT / "experiments" / "results" / "S15_partB_s12_closure.json", "experiments/results/S15_partB_s12_closure.json"),
        (ROOT / "experiments" / "results" / "S14_g0_universal_and_bieberbach.json", "experiments/results/S14_g0_universal_and_bieberbach.json"),
        (ROOT / "experiments" / "results" / "S14_partB_zipper_3m.json", "experiments/results/S14_partB_zipper_3m.json"),
        (ROOT / "experiments" / "results" / "S8B_local_and_torus_sat_results.json", "experiments/results/S8B_local_and_torus_sat_results.json"),
        # Independent audits & Palomar preflight records
        (ROOT / "docs" / "verifications" / "V4B_cycle3b_audit.md", "docs/verifications/V4B_cycle3b_audit.md"),
        (ROOT / "docs" / "verifications" / "V5_cycle4_audit.md", "docs/verifications/V5_cycle4_audit.md"),
        (ROOT / "docs" / "verifications" / "V6_cycle5_audit.md", "docs/verifications/V6_cycle5_audit.md"),
        (ROOT / "docs" / "verifications" / "palomar_a15_mechanical.json", "docs/verifications/palomar_a15_mechanical.json"),
        (ROOT / "docs" / "verifications" / "palomar_a15_review.json", "docs/verifications/palomar_a15_review.json"),
        (ROOT / "docs" / "verifications" / "palomar_a15_review_summary.md", "docs/verifications/palomar_a15_review_summary.md"),
        (PAPER2 / "audit" / "PAPER2_FACTUAL_AUDIT.md", "paper2/audit/PAPER2_FACTUAL_AUDIT.md"),
    ]
    for f in FIG_PDFS:
        zen_files.append((FIGS / f, f"paper2/figures/{f}"))
    # Include audited S15 SE meshes under structures/cycle5/s15/
    s15_dir = ROOT / "structures" / "cycle5" / "s15"
    if s15_dir.exists():
        for p in sorted(s15_dir.rglob("*")):
            if p.is_file() and p.suffix in {".fe", ".dmp"}:
                rel = p.relative_to(ROOT).as_posix()
                zen_files.append((p, rel))

    with zipfile.ZipFile(zen_zip, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for src, arc in zen_files:
            if not src.exists():
                raise FileNotFoundError(f"Missing Paper 2 Zenodo file: {src}")
            add_to_zip(zf, src, arc)

    verify_isolated_tectonic_compile(hex_zip)
    verify_isolated_tectonic_compile(arxiv_tar)

    print("\n=== BUILT PAPER 2 RELEASE ARCHIVES ===")
    manifest_lines = ["# Paper 2 Release Archive Checksums (SHA-256)\n"]
    for p in [hex_zip, arxiv_tar, ol_zip, j_zip, zen_zip]:
        digest = sha256_file(p)
        sz_mb = p.stat().st_size / (1024 * 1024)
        print(f"  {p.name:34s}  {sz_mb:6.2f} MiB  sha256={digest}")
        manifest_lines.append(f"- `{p.name}` ({sz_mb:.2f} MiB): `{digest}`")
    (RELEASE / "SHA256SUMS.md").write_text("\n".join(manifest_lines) + "\n", encoding="utf-8")
    print("Wrote paper2/release/SHA256SUMS.md")


def build_group4_note() -> None:
    NOTE_RELEASE.mkdir(parents=True, exist_ok=True)
    note_zip = NOTE_RELEASE / "zenodo_group4_note_package.zip"
    note_files: list[tuple[Path, str]] = [
        (ROOT / "LICENSE", "LICENSE"),
        (NOTE / ".zenodo.json", ".zenodo.json"),
        (NOTE / "README.md", "paper2_note/README.md"),
        (NOTE / "main.pdf", "paper2_note/main.pdf"),
        (NOTE / "main.tex", "paper2_note/main.tex"),
        (NOTE / "main.bbl", "paper2_note/main.bbl"),
        (NOTE / "references.bib", "paper2_note/references.bib"),
        (NOTE / "figures" / "fig4_s13_s16_landscape.pdf", "paper2_note/figures/fig4_s13_s16_landscape.pdf"),
        (ROOT / "experiments" / "results" / "S13_s9b_closure_results.json", "experiments/results/S13_s9b_closure_results.json"),
        (ROOT / "experiments" / "results" / "S9B_highsym_wyckoff_and_n56_results.json", "experiments/results/S9B_highsym_wyckoff_and_n56_results.json"),
        (ROOT / "experiments" / "results" / "S16_softsphere_wyckoff_results.json", "experiments/results/S16_softsphere_wyckoff_results.json"),
        (ROOT / "structures" / "candidates" / "s9b_N56_primitive.fe", "structures/candidates/s9b_N56_primitive.fe"),
        (ROOT / "docs" / "verifications" / "V4B_cycle3b_audit.md", "docs/verifications/V4B_cycle3b_audit.md"),
        (ROOT / "docs" / "verifications" / "V5_cycle4_audit.md", "docs/verifications/V5_cycle4_audit.md"),
        (ROOT / "docs" / "verifications" / "V6_cycle5_audit.md", "docs/verifications/V6_cycle5_audit.md"),
    ]
    with zipfile.ZipFile(note_zip, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for src, arc in note_files:
            if not src.exists():
                raise FileNotFoundError(f"Missing Group 4 Note Zenodo file: {src}")
            add_to_zip(zf, src, arc)

    # Isolated Tectonic smoke test for note
    with tempfile.TemporaryDirectory() as td:
        tdp = Path(td)
        for src, arc in [
            (NOTE / "main.tex", "main.tex"),
            (NOTE / "main.bbl", "main.bbl"),
            (NOTE / "references.bib", "references.bib"),
            (NOTE / "figures" / "fig4_s13_s16_landscape.pdf", "figures/fig4_s13_s16_landscape.pdf"),
        ]:
            dst = tdp / arc
            dst.parent.mkdir(parents=True, exist_ok=True)
            dst.write_bytes(src.read_bytes())
        tectonic = shutil.which("tectonic") or "/opt/homebrew/bin/tectonic"
        proc = subprocess.run([tectonic, "main.tex"], cwd=tdp, capture_output=True, text=True)
        if proc.returncode != 0 or not (tdp / "main.pdf").exists():
            raise RuntimeError(f"Isolated Tectonic compile FAILED for paper2_note:\n{proc.stderr[-1200:]}")
    print("  [OK] Isolated Tectonic compile passed: paper2_note/main.tex")

    digest = sha256_file(note_zip)
    sz_mb = note_zip.stat().st_size / (1024 * 1024)
    print(f"\n=== BUILT GROUP 4 NOTE ARCHIVE ===")
    print(f"  {note_zip.name:34s}  {sz_mb:6.2f} MiB  sha256={digest}")
    (NOTE_RELEASE / "SHA256SUMS.md").write_text(
        f"# Group 4 Archival Note Checksums (SHA-256)\n\n- `{note_zip.name}` ({sz_mb:.2f} MiB): `{digest}`\n",
        encoding="utf-8",
    )
    print("Wrote paper2_note/release/SHA256SUMS.md")


def main() -> None:
    build_paper2()
    build_group4_note()


if __name__ == "__main__":
    main()
