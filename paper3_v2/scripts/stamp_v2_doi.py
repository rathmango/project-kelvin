#!/usr/bin/env python3
"""
Stamp a newly reserved Zenodo Version DOI across all Paper 3 v2.0.0 metadata,
README, citation, and platform release drafts, then rebuild affected deterministic
release archives and synchronize SHA-256 checksums into RELEASE_NOTES_v3.1.0-paper3.md.

Usage:
  python3 -B paper3_v2/scripts/stamp_v2_doi.py --doi 10.5281/zenodo.XXXXXXX
"""
from __future__ import annotations

import argparse
from pathlib import Path
import re
import subprocess
import sys

sys.dont_write_bytecode = True

PAPER3_V2 = Path(__file__).resolve().parents[1]
DOI_RE = re.compile(r"^10\.\d{4,9}/[-._;()/:A-Za-z0-9]+$")
PLACEHOLDER_PLAIN = "<NEW_ZENODO_VERSION_DOI>"
PLACEHOLDER_HTML = "&lt;NEW_ZENODO_VERSION_DOI&gt;"

TARGETS = [
    PAPER3_V2 / "README.md",
    PAPER3_V2 / "CITATION.cff",
    PAPER3_V2 / ".zenodo.json",
    PAPER3_V2 / "release" / "github" / "RELEASE_NOTES_v3.1.0-paper3.md",
    PAPER3_V2 / "release" / "zenodo" / "zenodo_v2_draft_metadata.json",
    PAPER3_V2 / "release" / "hexagon" / "comments.txt",
    PAPER3_V2 / "release" / "hexagon" / "HEXAGON_v2_METADATA.md",
    PAPER3_V2 / "release" / "orcid" / "ORCID_WORKS_RECORD_v2.md",
]


def sync_release_notes_table() -> None:
    sums_path = PAPER3_V2 / "release" / "SHA256SUMS_v2.0.0.md"
    notes_path = PAPER3_V2 / "release" / "github" / "RELEASE_NOTES_v3.1.0-paper3.md"
    sums_text = sums_path.read_text(encoding="utf-8")
    row_re = re.compile(r"^\| `([^`]+)` \| `([^`]+)` \| ([^|]+?) \| `([0-9a-f]{64})` \|$", re.M)
    rows = row_re.findall(sums_text)
    assert len(rows) == 4, f"Expected 4 asset rows in SHA256SUMS_v2.0.0.md, got {len(rows)}"

    import hashlib
    sums_sha = hashlib.sha256(sums_path.read_bytes()).hexdigest()
    sums_kib = f"{sums_path.stat().st_size / 1024.0:.2f} KiB"

    new_lines = [
        "## Release Assets (verified deterministic builds; see `SHA256SUMS_v2.0.0.md`)",
        "",
        "| Asset | License | Size | SHA-256 |",
        "|---|---|---|---|",
    ]
    for name, lic, size_str, digest in rows:
        short_sz = size_str.split(" (")[0].strip()
        base_name = name.split("/")[-1]
        new_lines.append(f"| `{base_name}` | `{lic}` | {short_sz} | `{digest}` |")
    new_lines.append(f"| `SHA256SUMS_v2.0.0.md` | `CC-BY-4.0` | {sums_kib} | `{sums_sha}` |")
    replacement = "\n".join(new_lines)

    notes = notes_path.read_text(encoding="utf-8")
    updated, n = re.subn(
        r"## Release Assets \(verified deterministic builds; see `SHA256SUMS_v2\.0\.0\.md`\)\n\n\| Asset \| License \| Size \| SHA-256 \|\n\|---\|---\|---\|---\|\n(?:\|[^\n]+\n)+",
        replacement + "\n",
        notes,
        count=1,
    )
    assert n == 1, f"Failed to sync Release Assets table in {notes_path}"
    notes_path.write_text(updated, encoding="utf-8")
    print(f"[OK] Synchronized final SHA-256 table into {notes_path.name}")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--doi", required=True)
    ap.add_argument("--no-rebuild", action="store_true")
    args = ap.parse_args()
    doi = args.doi.strip()
    if not DOI_RE.fullmatch(doi):
        raise SystemExit(f"Invalid DOI format: {doi!r}")

    for path in TARGETS:
        txt = path.read_text(encoding="utf-8")
        new_txt = txt.replace(PLACEHOLDER_PLAIN, doi).replace(PLACEHOLDER_HTML, doi)
        assert PLACEHOLDER_PLAIN not in new_txt and PLACEHOLDER_HTML not in new_txt
        if new_txt != txt:
            path.write_text(new_txt, encoding="utf-8")
            print(f"[OK] Stamped {doi} into {path.relative_to(PAPER3_V2.parent)}")
        else:
            print(f"[INFO] Already stamped: {path.relative_to(PAPER3_V2.parent)}")

    # Verify zero remaining placeholders across paper3_v2/
    for p in sorted(PAPER3_V2.rglob("*")):
        if p.is_file() and p.suffix in (".md", ".cff", ".json", ".txt", ".tex"):
            data = p.read_text(encoding="utf-8", errors="ignore")
            assert "NEW_ZENODO_VERSION_DOI" not in data, f"Leftover placeholder in {p}"

    if not args.no_rebuild:
        build_script = PAPER3_V2 / "scripts" / "build_v2_release_packages.py"
        subprocess.run([sys.executable, "-B", str(build_script)], check=True)
        sync_release_notes_table()


if __name__ == "__main__":
    main()
