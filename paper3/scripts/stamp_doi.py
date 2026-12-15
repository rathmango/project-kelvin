#!/usr/bin/env python3
"""
Stamp a pre-reserved or minted Zenodo DOI consistently across all Paper 3
publication and metadata files, recompile paper3/main.pdf and paper3/main.bbl
with Tectonic, and rebuild the deterministic Zenodo v1.0.0 release packages.

Usage:
  python3 paper3/scripts/stamp_doi.py --doi 10.5281/zenodo.XXXXXXX [--no-rebuild]
"""
from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

sys.dont_write_bytecode = True

PAPER3 = Path(__file__).resolve().parents[1]
# Fixed build date of every Tectonic compilation of the release pipeline (the same value is used by
# verify_paper3.py and build_release_packages.py).
RELEASE_SOURCE_DATE_EPOCH = "1797100525"
DOI_REGEX = re.compile(r"^10\.\d{4,9}/[-._;()/:A-Za-z0-9]+$")


def stamp_files(target_dir: Path, doi: str) -> None:
    if not DOI_REGEX.match(doi):
        raise ValueError(f"Invalid DOI format: {doi!r}")
    doi_url = f"https://doi.org/{doi}"
    old = re.search(r'^doi:\s*"([^"]+)"$', (target_dir / "CITATION.cff").read_text(encoding="utf-8"), re.M)
    if not old or not DOI_REGEX.fullmatch(old[1]):
        raise RuntimeError("Missing previous Paper 3 DOI")
    # These local drafts are optional in an extracted two-archive build.
    drafts = {}
    for name in (
        "github/RELEASE_NOTES_v3.0.0-paper3.md",
        "hexagon/HEXAGON_METADATA.md",
        "orcid/ORCID_WORKS_RECORD.md",
        "zenodo/zenodo_draft_metadata.json",
    ):
        path = target_dir / "release" / name
        if path.exists():
            data = path.read_text(encoding="utf-8")
            # A release draft can already carry the reserved DOI before the manuscript does.
            if old[1] not in data and re.search(re.escape(doi) + r"(?=[\s)`}<]|$)", data):
                continue
            if old[1] not in data:
                raise RuntimeError(f"Paper 3 DOI out of sync in {name}")
            drafts[path] = data.replace(old[1], doi)

    # 1. paper3/main.tex (inside %% DOI_LINE_START %% ... %% DOI_LINE_END %%)
    tex_path = target_dir / "main.tex"
    tex = tex_path.read_text(encoding="utf-8")
    new_doi_line = (
        "%% DOI_LINE_START %%\n"
        "The complete manuscript source, vector figures, C99 interval-arithmetic headers and cores, "
        "Python verification harnesses, surrogate and corner geometry data, frozen SHA-256-chained JSON "
        "certificates, and isolated reproducibility runner (\\code{paper3\\slash scripts\\slash reproduce\\_all.sh}) "
        f"are archived on Zenodo at DOI \\href{{{doi_url}}}{{\\texttt{{{doi}}}}} "
        "(continuing Paper~1~\\cite{jeong2026a}, DOI \\href{https://doi.org/10.5281/zenodo.24756007}{\\texttt{10.5281/zenodo.24756007}}, "
        "and Paper~2~\\cite{jeong2026b}, DOI \\href{https://doi.org/10.5281/zenodo.24779921}{\\texttt{10.5281/zenodo.24779921}}) "
        "and on GitHub at \\url{https://github.com/rathmango/project-kelvin}.\n"
        "%% DOI_LINE_END %%"
    )
    tex_new, n_tex = re.subn(
        r"%% DOI_LINE_START %%.*?%% DOI_LINE_END %%",
        lambda _: new_doi_line,
        tex,
        flags=re.S,
    )
    if n_tex != 1:
        raise RuntimeError(f"Expected exactly 1 %% DOI_LINE_START %% block in {tex_path}, found {n_tex}")
    tex_path.write_text(tex_new, encoding="utf-8")
    print(f"[OK] Stamped DOI into {tex_path}")

    # 2. paper3/CITATION.cff (top-level doi: and 2-space-indented preferred-citation doi:/url:)
    cff_path = target_dir / "CITATION.cff"
    cff = cff_path.read_text(encoding="utf-8")
    cff_new, n_cff = re.subn(r'^doi:\s*".*"$', f'doi: "{doi}"', cff, flags=re.M)
    if n_cff != 1:
        raise RuntimeError(f"Expected exactly 1 top-level doi: line in {cff_path}, found {n_cff}")
    cff_new, n_pref_doi = re.subn(r'^  doi:\s*".*"$', f'  doi: "{doi}"', cff_new, flags=re.M)
    cff_new, n_pref_url = re.subn(r'^  url:\s*"https://doi\.org/.*"$', f'  url: "{doi_url}"', cff_new, flags=re.M)
    if n_pref_doi != 1 or n_pref_url != 1:
        raise RuntimeError(
            f"Expected 1 preferred-citation doi/url pair in {cff_path}, found ({n_pref_doi}, {n_pref_url})"
        )
    cff_path.write_text(cff_new, encoding="utf-8")
    print(f"[OK] Stamped DOI into {cff_path}")

    # 3. paper3/.zenodo.json
    zen_path = target_dir / ".zenodo.json"
    zen_obj = json.loads(zen_path.read_text(encoding="utf-8"))
    desc = zen_obj.get("description", "")
    desc_new, n_zen = re.subn(
        r"DOI <code>10\.5281/zenodo\.[^<]+</code>",
        f"DOI <code>{doi}</code>",
        desc,
        count=1,
    )
    if n_zen != 1:
        raise RuntimeError(f"Could not find Paper 3 DOI placeholder in {zen_path} description")
    zen_obj["description"] = desc_new
    zen_path.write_text(json.dumps(zen_obj, indent=2, ensure_ascii=True) + "\n", encoding="utf-8")
    print(f"[OK] Stamped DOI into {zen_path}")

    # 4. paper3/README.md
    readme_path = target_dir / "README.md"
    readme = readme_path.read_text(encoding="utf-8")
    readme_new, n_rm = re.subn(
        r"(\*\*Archival DOI:\*\*\s*`)10\.5281/zenodo\.[^`]+(`)",
        rf"\g<1>{doi}\g<2>",
        readme,
        count=1,
    )
    if n_rm != 1:
        raise RuntimeError(f"Could not locate **Archival DOI:** line in {readme_path}")
    readme_path.write_text(readme_new, encoding="utf-8")
    print(f"[OK] Stamped DOI into {readme_path}")

    # 5. paper3/supplement/REPRODUCIBILITY.md
    repro_path = target_dir / "supplement" / "REPRODUCIBILITY.md"
    if repro_path.exists():
        repro = repro_path.read_text(encoding="utf-8")
        repro_new, n_rp = re.subn(
            r"(DOI:\s*`)10\.5281/zenodo\.[^`]+(`)",
            rf"\g<1>{doi}\g<2>",
            repro,
            count=1,
        )
        if n_rp != 1:
            raise RuntimeError(f"Could not locate DOI: placeholder in {repro_path}")
        repro_path.write_text(repro_new, encoding="utf-8")
        print(f"[OK] Stamped DOI into {repro_path}")

    for path, content in drafts.items():
        path.write_text(content, encoding="utf-8")
        print(f"[OK] Stamped DOI into {path}")


def main() -> None:
    ap = argparse.ArgumentParser(description="Stamp pre-reserved Zenodo DOI across Paper 3 artifacts.")
    ap.add_argument("--doi", required=True, help="Zenodo DOI, e.g. 10.5281/zenodo.12345678")
    ap.add_argument(
        "--target-dir",
        default=str(PAPER3),
        help="Target paper3 directory (defaults to paper3/; override for dry-run tests)",
    )
    ap.add_argument("--no-rebuild", action="store_true", help="Stamp files without recompiling PDF/tarballs")
    args = ap.parse_args()

    target_dir = Path(args.target_dir).resolve()
    doi = args.doi.strip()
    stamp_files(target_dir, doi)

    if args.no_rebuild:
        print(f"[OK] Stamped {doi} (--no-rebuild specified).")
        return

    tectonic = shutil.which("tectonic") or "/opt/homebrew/bin/tectonic"
    # Same fixed build date as verify_paper3.py and build_release_packages.py (RELEASE_SOURCE_DATE_EPOCH).
    tex_env = os.environ.copy()
    tex_env["SOURCE_DATE_EPOCH"] = RELEASE_SOURCE_DATE_EPOCH
    subprocess.run([tectonic, "--keep-intermediates", "main.tex"], cwd=target_dir, check=True, env=tex_env)
    for ext in (".aux", ".log", ".out", ".blg", ".bcf", ".run.xml"):
        p = target_dir / f"main{ext}"
        if p.exists():
            p.unlink()
    print(f"[OK] Recompiled {target_dir / 'main.pdf'} and main.bbl with stamped DOI {doi}")

    build_script = target_dir / "scripts" / "build_release_packages.py"
    if build_script.exists():
        subprocess.run([sys.executable, str(build_script)], check=True)
    print(f"\nALL PAPER 3 ARTIFACTS STAMPED WITH {doi} AND REBUILT CLEANLY.")


if __name__ == "__main__":
    main()
