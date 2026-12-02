#!/usr/bin/env python3
"""
Stamp a pre-reserved Zenodo DOI (and optional Palomar / arXiv IDs) consistently across all
Paper 1 publication files, recompile paper/main.pdf with Tectonic, and rebuild all five
release archives under paper/release/.

Usage:
  .venv/bin/python paper/scripts/stamp_doi.py --doi 10.5281/zenodo.XXXXXXX \
      [--palomar PALOMAR-2026-12-XX-XXXXXX] [--arxiv 2612.XXXXX]
"""

from __future__ import annotations

import argparse
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PAPER = ROOT / "paper"
RELEASE = PAPER / "release"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--doi", required=True, help="Pre-reserved or minted Zenodo DOI, e.g. 10.5281/zenodo.12345678")
    ap.add_argument("--palomar", default=None, help="Optional Palomar entry ID, e.g. PALOMAR-2026-12-03-000001")
    ap.add_argument("--arxiv", default=None, help="Optional arXiv ID, e.g. 2612.12345")
    args = ap.parse_args()

    doi = args.doi.strip()
    if not re.match(r"^10\.\d{4,9}/[-._;()/:A-Za-z0-9]+$", doi):
        raise ValueError(f"Invalid DOI format: {doi}")
    doi_url = f"https://doi.org/{doi}"

    # 1. paper/main.tex
    tex_path = PAPER / "main.tex"
    tex = tex_path.read_text(encoding="utf-8")
    extra_links = f"The permanent archival snapshot of this release carries Zenodo DOI \\href{{{doi_url}}}{{\\texttt{{{doi}}}}}"
    if args.palomar:
        extra_links += f" and Palomar Registry entry \\href{{https://palomar-registry.org/entry?id={args.palomar}}}{{\\texttt{{{args.palomar}}}}}"
    extra_links += "."
    new_block = f"%% DOI_LINE_START %%\n{extra_links}\n%% DOI_LINE_END %%"
    tex_new, n = re.subn(
        r"%% DOI_LINE_START %%.*?%% DOI_LINE_END %%",
        lambda _: new_block,
        tex,
        flags=re.S,
    )
    if n != 1:
        raise RuntimeError("Could not locate unique %% DOI_LINE_START %% block in paper/main.tex")
    tex_path.write_text(tex_new, encoding="utf-8")
    print(f"[OK] Stamped DOI into {tex_path}")

    # 2. CITATION.cff
    cff_path = ROOT / "CITATION.cff"
    cff = cff_path.read_text(encoding="utf-8")
    if re.search(r"^doi:", cff, flags=re.M):
        cff = re.sub(r"^doi:.*$", f'doi: "{doi}"', cff, flags=re.M)
    else:
        cff = re.sub(r"^# doi:.*$", f'doi: "{doi}"', cff, flags=re.M)
    cff_path.write_text(cff, encoding="utf-8")
    print(f"[OK] Stamped DOI into {cff_path}")

    # 3. formalization.yaml
    fy_path = ROOT / "formalization.yaml"
    fy = fy_path.read_text(encoding="utf-8")
    if 'id: "doi:' not in fy.split("sources:")[1].split("On the division")[0]:
        fy = fy.replace(
            '    type: "original-proof"\n',
            f'    id: "doi:{doi}"\n    type: "original-proof"\n',
            1,
        )
    else:
        fy = re.sub(r'id: "doi:10\.5281/zenodo\.[^"]+"', f'id: "doi:{doi}"', fy, count=1)
    fy_path.write_text(fy, encoding="utf-8")
    print(f"[OK] Stamped DOI into {fy_path}")

    # 4. HEXAGON_METADATA.md, JOURNAL_SUBMISSION_GUIDE.md, ORCID_WORKS_RECORD.bib, ARXIV_METADATA.txt
    for rel, pat, rep in [
        (RELEASE / "HEXAGON_METADATA.md", r"PENDING_RESERVATION|10\.5281/zenodo\.[0-9A-Za-z]+", doi),
        (RELEASE / "JOURNAL_SUBMISSION_GUIDE.md", r"PENDING_ZENODO_DOI|10\.5281/zenodo\.[0-9A-Za-z]+", doi),
        (RELEASE / "ORCID_WORKS_RECORD.bib", r"10\.5281/zenodo\.[0-9A-Za-z]+", doi),
    ]:
        txt = rel.read_text(encoding="utf-8")
        txt = re.sub(pat, rep, txt)
        if args.palomar and rel.name == "HEXAGON_METADATA.md":
            txt = txt.replace(
                "`https://palomar-registry.org/` *(stamp exact `PALOMAR-2026-...` ID after registration)*",
                f"`https://palomar-registry.org/entry?id={args.palomar}` (`{args.palomar}`)",
            )
        rel.write_text(txt, encoding="utf-8")
        print(f"[OK] Updated {rel}")

    arxiv_meta = RELEASE / "ARXIV_METADATA.txt"
    atxt = arxiv_meta.read_text(encoding="utf-8")
    if doi not in atxt:
        atxt = atxt.replace(
            "https://github.com/rathmango/project-kelvin",
            f"https://github.com/rathmango/project-kelvin (Zenodo DOI: {doi})",
        )
        arxiv_meta.write_text(atxt, encoding="utf-8")
        print(f"[OK] Updated {arxiv_meta}")

    # 5. Recompile paper/main.pdf via Tectonic and update paper/main.bbl
    subprocess.run(["tectonic", "--keep-intermediates", "main.tex"], cwd=PAPER, check=True)
    for ext in [".aux", ".log", ".out", ".blg", ".bcf", ".run.xml"]:
        p = PAPER / f"main{ext}"
        if p.exists():
            p.unlink()
    print("[OK] Recompiled paper/main.pdf with stamped DOI")

    # 6. Rebuild all release bundles
    subprocess.run([sys.executable, str(PAPER / "scripts" / "build_release_packages.py")], check=True)
    print(f"\nALL ARTIFACTS STAMPED WITH {doi} AND REBUILT CLEANLY.")


if __name__ == "__main__":
    main()
