#!/usr/bin/env python3
"""
Stamp a pre-reserved Zenodo DOI (and optional Palomar / arXiv IDs) consistently across all
Paper 2 publication files, recompile paper2/main.pdf with Tectonic, and rebuild all five
release archives under paper2/release/.

Usage:
  python3 paper2/scripts/stamp_doi.py --doi 10.5281/zenodo.XXXXXXX \
      [--palomar PALOMAR-2026-12-XX-XXXXXX]
"""
from __future__ import annotations

import argparse
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PAPER2 = ROOT / "paper2"
RELEASE = PAPER2 / "release"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--doi", required=True, help="Pre-reserved or minted Zenodo DOI, e.g. 10.5281/zenodo.12345678")
    ap.add_argument("--palomar", default=None, help="Optional official Palomar entry ID")
    args = ap.parse_args()

    doi = args.doi.strip()
    if not re.match(r"^10\.\d{4,9}/[-._;()/:A-Za-z0-9]+$", doi):
        raise ValueError(f"Invalid DOI format: {doi}")
    doi_url = f"https://doi.org/{doi}"

    # 1. paper2/main.tex
    tex_path = PAPER2 / "main.tex"
    tex = tex_path.read_text(encoding="utf-8")
    extra_links = (
        f"The archival release package for Paper~2 carries Zenodo DOI "
        f"\\href{{{doi_url}}}{{\\texttt{{{doi}}}}} "
        f"(linked to Paper~1 DOI \\href{{https://doi.org/10.5281/zenodo.24756008}}{{\\texttt{{10.5281/zenodo.24756008}}}})"
    )
    if args.palomar:
        extra_links += (
            f" and Palomar Registry entry "
            f"\\href{{https://palomar-registry.org/entry?id={args.palomar}}}{{\\texttt{{{args.palomar}}}}}"
        )
    extra_links += "."
    new_block = f"%% DOI_LINE_START %%\n{extra_links}\n%% DOI_LINE_END %%"
    tex_new, n = re.subn(
        r"%% DOI_LINE_START %%.*?%% DOI_LINE_END %%",
        lambda _: new_block,
        tex,
        flags=re.S,
    )
    if n != 1:
        raise RuntimeError("Could not locate unique %% DOI_LINE_START %% block in paper2/main.tex")
    tex_path.write_text(tex_new, encoding="utf-8")
    print(f"[OK] Stamped DOI into {tex_path}")

    # 2. paper2/CITATION.cff
    cff_path = PAPER2 / "CITATION.cff"
    cff = cff_path.read_text(encoding="utf-8")
    if re.search(r"^doi:", cff, flags=re.M):
        cff = re.sub(r"^doi:.*$", f'doi: "{doi}"', cff, flags=re.M)
    else:
        cff = re.sub(r"^# doi:.*$", f'doi: "{doi}"', cff, flags=re.M)
    cff_path.write_text(cff, encoding="utf-8")
    print(f"[OK] Stamped DOI into {cff_path}")

    # 3. formalization_a15/formalization.yaml (first source = Paper 2)
    fy_path = ROOT / "formalization_a15" / "formalization.yaml"
    fy = fy_path.read_text(encoding="utf-8")
    if 'id: "doi:' not in fy.split("sources:")[1].split("Weaire")[0]:
        fy = fy.replace(
            '    type: "preprint"\n',
            f'    id: "doi:{doi}"\n    type: "preprint"\n',
            1,
        )
    else:
        fy = re.sub(r'id: "doi:10\.5281/zenodo\.[^"]+"', f'id: "doi:{doi}"', fy, count=1)
    fy_path.write_text(fy, encoding="utf-8")
    print(f"[OK] Stamped DOI into {fy_path}")

    # 4. HEXAGON_METADATA.md, JOURNAL_SUBMISSION_GUIDE.md, ORCID_WORKS_RECORD.bib, ARXIV_METADATA.txt
    for rel, pat in [
        (RELEASE / "HEXAGON_METADATA.md", r"PENDING_RESERVATION"),
        (RELEASE / "JOURNAL_SUBMISSION_GUIDE.md", r"PENDING_ZENODO_DOI"),
        (RELEASE / "ORCID_WORKS_RECORD.bib", r"PENDING_ZENODO_DOI"),
    ]:
        txt = rel.read_text(encoding="utf-8")
        txt = re.sub(pat, doi, txt)
        if args.palomar and rel.name == "HEXAGON_METADATA.md":
            txt = txt.replace(
                "*(stamp official `PALOMAR-2026-...` ID only after official public Palomar registration succeeds)*",
                f"(Official Palomar ID: `{args.palomar}`, `https://palomar-registry.org/entry?id={args.palomar}`)",
            )
        rel.write_text(txt, encoding="utf-8")
        print(f"[OK] Updated {rel}")

    arxiv_meta = RELEASE / "ARXIV_METADATA.txt"
    atxt = arxiv_meta.read_text(encoding="utf-8")
    if doi not in atxt:
        atxt = atxt.replace(
            "branch paper2-release;",
            f"branch paper2-release; Zenodo DOI: {doi};",
        )
        arxiv_meta.write_text(atxt, encoding="utf-8")
        print(f"[OK] Updated {arxiv_meta}")

    # 5. Recompile paper2/main.pdf via Tectonic
    subprocess.run(["tectonic", "--keep-intermediates", "main.tex"], cwd=PAPER2, check=True)
    for ext in [".aux", ".log", ".out", ".blg", ".bcf", ".run.xml"]:
        p = PAPER2 / f"main{ext}"
        if p.exists():
            p.unlink()
    print("[OK] Recompiled paper2/main.pdf with stamped DOI")

    # 6. Rebuild all release bundles
    subprocess.run([sys.executable, str(PAPER2 / "scripts" / "build_release_packages.py")], check=True)
    print(f"\nALL PAPER 2 ARTIFACTS STAMPED WITH {doi} AND REBUILT CLEANLY.")


if __name__ == "__main__":
    main()
