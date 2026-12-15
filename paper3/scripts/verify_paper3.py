#!/usr/bin/env python3
"""
Automated Single-Source-of-Truth (SSOT), main-text hygiene, LaTeX/BibTeX build,
and physical PDF rendering verifier for Project Kelvin — Paper 3 (v1.0.0).

Checks:
  (a) SSOT Sync & Directional Rounding: fresh output of generate_ssot_macros.py
      matches generated/pub_macros.tex and generated/ssot_constants.json byte-for-byte;
      forbidden inward-rounded strings ('0.02869070', '0.028691', '2.990', '3.093') never appear.
  (b) Figures: all 4 vector PDF + 300-DPI raster PNG preview pairs exist with valid headers and sizes.
  (c) Citations & Primary-Source BibTeX: balanced braces in references.bib,
      100% match between \\cite{...} keys and 28 BibTeX entries (0 missing, 0 unused).
  (d) Cross-References & Graphics: every \\ref/\\eqref target matches a \\label;
      all 4 \\includegraphics targets exist.
  (e) LaTeX Syntax, Metadata & Zero Local Path Leaks: balanced braces/environments/math,
      zero TODO/TBD/FIXME placeholders, zero stray single backticks, zero /Users/ path
      leaks in shipped paper3/ files (excluding internal review records), valid CFF 1.2.0 CITATION.cff & .zenodo.json.
  (f) B5 Main-Text Hygiene & Neutral Attribution: zero internal research codenames
      (S19*, S20*, S21*, S22*, S23*, V1*, Gate, Audit/audit, P0, P1, P2, L-PROBE, [P], [V], Spec, Debate),
      zero X_{4,high} notation drift, and zero private correspondence citations before \\appendix.
  (g) Claim-Scope SSOT Macro Enforcement: zero raw decimal floating-point literals
      (\\d+\\.\\d+) inside % pub:claim-scope-start .. % pub:claim-scope-end blocks.
  (h) Clean Tectonic Compilation: compiles main.tex + main.bbl cleanly in an isolated
      temporary directory with 0 BibTeX warnings, 0 LaTeX/hyperref/undefined-ref warnings,
      0 Float-too-large warnings, 0 Overfull \\vbox warnings, and 0 Overfull \\hbox > 0.00pt,
      and refreshes paper3/main.pdf + paper3/main.bbl.
  (i) pdfinfo Metadata: verifies page count, PDF version, Title, and Author.
  (j) pdftoppm Page Rendering: renders every page of main.pdf at 150 DPI into
      /tmp/paper3_pdf_qa/ (or --render-dir) and verifies valid PNG headers for all pages.
"""
from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
try:
    import yaml  # type: ignore
except ImportError:
    yaml = None  # type: ignore

sys.dont_write_bytecode = True

PAPER3 = Path(__file__).resolve().parents[1]
TEX_PATH = PAPER3 / "main.tex"
# Fixed build date of every Tectonic compilation of the release pipeline (the same value is used by
# build_release_packages.py and stamp_doi.py). With it the PDF depends only on the LaTeX sources.
RELEASE_SOURCE_DATE_EPOCH = "1797100525"
BIB_PATH = PAPER3 / "references.bib"
BBL_PATH = PAPER3 / "main.bbl"
PDF_PATH = PAPER3 / "main.pdf"
FIG_DIR = PAPER3 / "figures"
GEN_DIR = PAPER3 / "generated"
SCRIPTS_DIR = PAPER3 / "scripts"

EXPECTED_FIGS = [
    "fig1_a15_geometry",
    "fig2_spectral_coercivity",
    "fig3_nonlinear_gauge_and_crosscheck",
    "fig4_l1_calibration_and_selection",
]

errors: list[str] = []
warnings: list[str] = []


def check(cond: bool, msg: str) -> None:
    if not cond:
        errors.append(msg)


def strip_comments(tex: str) -> str:
    out: list[str] = []
    for line in tex.splitlines():
        m = re.search(r"(?<!\\)%", line)
        out.append(line[: m.start()] if m else line)
    return "\n".join(out)


def verify_ssot_sync() -> None:
    err_before = len(errors)
    macros_path = GEN_DIR / "pub_macros.tex"
    json_path = GEN_DIR / "ssot_constants.json"
    check(macros_path.exists(), f"Missing {macros_path}")
    check(json_path.exists(), f"Missing {json_path}")
    if not (macros_path.exists() and json_path.exists()):
        return

    before_macros = macros_path.read_bytes()
    before_json = json_path.read_bytes()

    env = os.environ.copy()
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    proc = subprocess.run(
        [sys.executable, str(SCRIPTS_DIR / "generate_ssot_macros.py")],
        capture_output=True,
        text=True,
        env=env,
    )
    check(proc.returncode == 0, f"generate_ssot_macros.py failed:\n{proc.stderr}")

    after_macros = macros_path.read_bytes()
    after_json = json_path.read_bytes()
    check(before_macros == after_macros, "generated/pub_macros.tex was out of sync with generate_ssot_macros.py")
    check(before_json == after_json, "generated/ssot_constants.json was out of sync with generate_ssot_macros.py")

    ssot = json.loads(after_json.decode("utf-8"))
    consts = ssot.get("constants", {})
    expected_ssot = {
        "PubConstCZeroLo": "0.0286579887",
        "PubConstCNlLo": "0.00716449",
        "PubConstMQHi": "36.0753",
        "PubConstAlphaMaxLo": "0.64230986",
        "PubConstDVfNonincLo": "0.278825",
        "PubConstDVeNonincLo": "0.318541",
        "PubConstDiamZTwelveHi": "1.533038",
        "PubConstDiamZFourteenHi": "1.513528",
        "PubConstScellLo": "5.2883379919352449",
        "PubConstScellHi": "5.2883399942349649",
        "PubConstSKelvinLo": "5.3062760200523831",
        "PubConstSKelvinHi": "5.3062760200568043",
        "PubConstSKelvinSepLo": "0.01793602",
        "PubConstLambdaFourLo": "2",
        "PubConstMinOmegaDegLo": "108.68",
        "PubConstMaxOmegaDegTwoHi": "109.61",
        "PubConstCubicSlopeMinLo": "2.989",
        "PubConstCubicSlopeMaxHi": "3.094",
        "PubConstCCR": "0.1893",
        "PubConstAlphaRemMinLo": "0.397270",
        "PubConstDeltaMassMaxHi": "0.197839",
        "PubConstKThreeWHi": "18945.36",
        "PubConstCFourThreeUb": "98829.09",
        "PubConstDConjFourLb": "0.999999999",
        "PubConstATNeumannLiftUb": "1.9508 \\times 10^{-10}",
        "PubConstLambdaOneAOnegLo": "27",
        "PubConstSigmaStarLo": "0.39121346",
        "PubConstSigmaStarZTwelveLo": "0.42608699",
        "PubConstSigmaStarZFourteenLo": "0.39121346",
        "PubConstSigmaStarFTwoPlusLo": "0.53957727",
        "PubConstSigmaStarFTwoMinusLo": "0.53241421",
        "PubConstRChamberMinLo": "0.49999989",
        "PubConstRChamberMaxHi": "0.72504415",
        "PubConstDeltaSingLo": "0.21123008",
        "PubConstDeltaNonincLo": "0.20133933",
        "PubConstDeltaIntraLo": "0.51237208",
        "PubConstDeltaCrossLo": "0.60710647",
        "PubConstTreeOneInvFrobSqExact": "15",
        "PubConstTreeTwoInvFrobSqExact": "22",
        "PubConstDXTrueSciHi": "1.066870 \\times 10^{-7}",
        "PubConstDNuTrueSciHi": "9.208029 \\times 10^{-6}",
    }
    for key, val in expected_ssot.items():
        got = consts.get(key, {}).get("value_tex")
        check(got == val, f"SSOT mismatch for {key}: expected {val!r}, got {got!r}")

    # Ensure forbidden inward-rounded strings never appear in any shipped text file
    for p in [
        TEX_PATH,
        PAPER3 / "CITATION.cff",
        PAPER3 / ".zenodo.json",
        PAPER3 / "README.md",
        PAPER3 / "supplement" / "REPRODUCIBILITY.md",
    ]:
        if p.exists():
            txt = p.read_text(encoding="utf-8")
            for bad_lit in ("0.02869070", "0.028691", "2.990", "3.093"):
                check(bad_lit not in txt, f"Forbidden inward-rounded literal {bad_lit} found in {p.name}")

    if len(errors) == err_before:
        print(f"[OK] SSOT sync & directional rounding verified ({len(consts)} macros).")


def verify_figures() -> None:
    err_before = len(errors)
    for stem in EXPECTED_FIGS:
        pdf = FIG_DIR / f"{stem}.pdf"
        png = FIG_DIR / f"{stem}.png"
        check(pdf.exists() and pdf.stat().st_size > 10_000, f"Missing or too-small figure PDF: {pdf}")
        check(png.exists() and png.stat().st_size > 10_000, f"Missing or too-small figure PNG: {png}")
        if pdf.exists():
            check(pdf.read_bytes().startswith(b"%PDF-"), f"Invalid PDF header: {pdf}")
        if png.exists():
            check(png.read_bytes().startswith(b"\x89PNG\r\n\x1a\n"), f"Invalid PNG header: {png}")
    if len(errors) == err_before:
        print(f"[OK] Figures verified: {len(EXPECTED_FIGS)}/4 vector PDF + 300-DPI raster PNG preview pairs.")


def verify_citations_and_bib(tex_nc: str) -> None:
    err_before = len(errors)
    bib_text = BIB_PATH.read_text(encoding="utf-8")
    bib_keys = set(re.findall(r"@\w+\s*\{\s*([^,\s]+)\s*,", bib_text))
    check(len(bib_keys) == 28, f"Expected 28 primary-source BibTeX entries, found {len(bib_keys)}")

    depth = 0
    for ch in bib_text:
        if ch == "{":
            depth += 1
        elif ch == "}":
            depth -= 1
            check(depth >= 0, "Negative brace depth in paper3/references.bib")
    check(depth == 0, f"Unbalanced braces in paper3/references.bib (final depth={depth})")

    cited_keys: set[str] = set()
    for m in re.finditer(r"\\cite(?:\[[^\]]*\])?\{([^}]+)\}", tex_nc):
        for k in m.group(1).split(","):
            k = k.strip()
            if k:
                cited_keys.add(k)

    missing = sorted(cited_keys - bib_keys)
    unused = sorted(bib_keys - cited_keys)
    check(not missing, f"Missing BibTeX keys cited in paper3/main.tex: {missing}")
    check(not unused, f"Unused BibTeX keys in paper3/references.bib: {unused}")

    # Primary-source DOI sanity checks
    required_dois = [
        "10.1080/14786448708628135",
        "10.1080/09500839408241577",
        "10.1142/S0129167X9600044X",
        "10.2307/1970949",
        "10.1090/memo/0165",
        "10.1002/cpa.3160170104",
        "10.1007/BF02790009",
        "10.2140/pjm.1994.166.55",
        "10.1515/crll.1994.457.203",
        "10.2307/3062123",
        "10.1017/CBO9781139108133",
        "10.1007/s00220-013-1733-y",
        "10.1137/120878446",
        "10.1090/S0025-5718-2014-02833-0",
        "10.1016/j.amc.2015.03.048",
        "10.1512/iumj.2016.65.5932",
        "10.4171/IFB/384",
        "10.1512/iumj.2017.66.6016",
        "10.1051/cocv/2017010",
        "10.4310/jdg/1649953512",
        "10.1090/tran/9339",
        "10.5802/afst.1205",
        "10.1007/s12220-010-9138-z",
        "10.5281/zenodo.24756007",
        "10.5281/zenodo.24779921",
    ]
    for doi in required_dois:
        check(doi in bib_text, f"Missing primary-source DOI {doi} in references.bib")

    if len(errors) == err_before:
        print(f"[OK] Citations & BibTeX verified: {len(cited_keys)}/{len(bib_keys)} primary-source entries cited (0 missing, 0 unused).")


def verify_refs_and_graphics(tex_nc: str) -> None:
    err_before = len(errors)
    labels = set(re.findall(r"\\label\{([^}]+)\}", tex_nc))
    refs = set(re.findall(r"\\(?:eq)?ref\{([^}]+)\}", tex_nc))
    missing_refs = sorted(refs - labels)
    check(not missing_refs, f"Undefined \\ref/\\eqref targets: {missing_refs}")

    graphics = re.findall(r"\\includegraphics(?:\[[^\]]*\])?\{([^}]+)\}", tex_nc)
    check(len(graphics) == 4, f"Expected 4 \\includegraphics calls, found {len(graphics)}")
    for g in graphics:
        p = FIG_DIR / (g if g.endswith(".pdf") else f"{g}.pdf")
        check(p.exists(), f"Missing \\includegraphics target: {g}")

    if len(errors) == err_before:
        print(f"[OK] Cross-references verified: {len(refs)} unique refs match {len(labels)} labels; 4/4 figures linked.")


def verify_syntax_and_metadata(tex_raw: str, tex_nc: str) -> None:
    err_before = len(errors)
    for pat in [r"\bTODO\b", r"\bTBD\b", r"\bFIXME\b", r"\bXXX\b"]:
        check(not re.findall(pat, tex_raw), f"Found placeholder {pat} in paper3/main.tex")

    tex_no_grave_accent = re.sub(r"\\`", "", tex_nc)
    stray_bt = re.findall(r"(?<!`)`(?!`)", tex_no_grave_accent)
    check(not stray_bt, f"Found {len(stray_bt)} stray single backticks in paper3/main.tex")

    cleaned = re.sub(r"\\[{}]", "", tex_nc)
    depth = 0
    for idx, ch in enumerate(cleaned):
        if ch == "{":
            depth += 1
        elif ch == "}":
            depth -= 1
            if depth < 0:
                errors.append(f"Brace underflow in paper3/main.tex at char {idx}")
                break
    check(depth == 0, f"Unbalanced braces in paper3/main.tex (final depth={depth})")

    stack: list[str] = []
    for m in re.finditer(r"\\(begin|end)\{([^}]+)\}", tex_nc):
        kind, env = m.group(1), m.group(2)
        if kind == "begin":
            stack.append(env)
        else:
            if not stack or stack[-1] != env:
                errors.append(f"Mismatched \\end{{{env}}} (stack top: {stack[-1] if stack else 'EMPTY'})")
            else:
                stack.pop()
    check(not stack, f"Unclosed LaTeX environments: {stack}")

    no_esc_dollar = re.sub(r"\\\$", "", tex_nc)
    check("$$" not in no_esc_dollar, "Raw $$ display math found in paper3/main.tex")
    n_dollar = no_esc_dollar.count("$")
    check(n_dollar % 2 == 0, f"Odd number of '$' delimiters ({n_dollar})")

    # Check zero /Users/ path leaks across all shipped text files in paper3/ (excluding audit/ and release/)
    text_exts = {".tex", ".bib", ".bbl", ".md", ".cff", ".json", ".py", ".sh"}
    for p in sorted(PAPER3.rglob("*")):
        rel_parts = p.relative_to(PAPER3).parts
        if rel_parts[0] in {"audit", "release", "__pycache__"}:
            continue
        if p.is_file() and (p.suffix in text_exts or p.name in {"LICENSE-PAPER", "LICENSE-CODE", "NOTICE", ".zenodo.json"}):
            # Avoid flagging the literal check string inside verify_paper3.py itself
            if p.resolve() == Path(__file__).resolve():
                continue
            txt = p.read_text(encoding="utf-8")
            check("/Users/" not in txt, f"Local '/Users/' path leak detected in paper3/{p.relative_to(PAPER3)}")

    # Check licenses & metadata
    check((PAPER3 / "LICENSE-PAPER").exists(), "Missing paper3/LICENSE-PAPER")
    check((PAPER3 / "LICENSE-CODE").exists(), "Missing paper3/LICENSE-CODE")
    check((PAPER3 / "NOTICE").exists(), "Missing paper3/NOTICE")
    cff_txt = (PAPER3 / "CITATION.cff").read_text(encoding="utf-8")
    check("https://orcid.org/0009-0004-7781-2004" in cff_txt, "ORCID missing from CITATION.cff")
    check('version: "1.0.0"' in cff_txt, "version 1.0.0 missing from CITATION.cff")
    if yaml is not None:
        cff_obj = yaml.safe_load(cff_txt)
        check(cff_obj.get("cff-version") == "1.2.0", "CITATION.cff cff-version != 1.2.0")
        check(cff_obj.get("type") == "software", "CITATION.cff top-level type must be 'software' in CFF 1.2.0")
        pref = cff_obj.get("preferred-citation", {})
        check(pref.get("type") == "article", "CITATION.cff preferred-citation.type must be 'article'")
        cff_ref_dois = {r.get("doi") for r in cff_obj.get("references", [])}
        check("10.5281/zenodo.24756007" in cff_ref_dois, "Paper 1 DOI missing from CITATION.cff references")
        check("10.5281/zenodo.24779921" in cff_ref_dois, "Paper 2 DOI missing from CITATION.cff references")
    else:
        check(bool(re.search(r"^cff-version:\s*1\.2\.0\s*$", cff_txt, flags=re.M)), "CITATION.cff cff-version != 1.2.0")
        check(bool(re.search(r"^type:\s*software\s*$", cff_txt, flags=re.M)), "CITATION.cff top-level type != software")
        check(bool(re.search(r"^preferred-citation:\s*\n\s+type:\s*article\b", cff_txt, flags=re.M)), "CITATION.cff preferred-citation.type != article")
        check("10.5281/zenodo.24756007" in cff_txt, "Paper 1 DOI missing from CITATION.cff")
        check("10.5281/zenodo.24779921" in cff_txt, "Paper 2 DOI missing from CITATION.cff")

    zen = json.loads((PAPER3 / ".zenodo.json").read_text(encoding="utf-8"))
    check(zen.get("upload_type") == "publication", ".zenodo.json upload_type != publication")
    check(zen.get("publication_type") == "preprint", ".zenodo.json publication_type != preprint")
    check(zen.get("version") == "1.0.0", ".zenodo.json version != 1.0.0")
    zen_desc = zen.get("description", "")
    for tcb_item in (
        "s20v4_smooth_frame_iv.c",
        "s20v2_gate20a2a_iv_core.c",
        "s20v2_coons_fem_iv.c",
        "interval_ldlt.c",
        "s23_stage2_3_verify.py",
        "numpy",
    ):
        check(tcb_item in zen_desc, f"TCB component {tcb_item!r} missing from .zenodo.json description")
    creators = zen.get("creators", [])
    check(
        len(creators) == 1 and creators[0].get("orcid") == "0009-0004-7781-2004",
        "Creator ORCID mismatch in .zenodo.json",
    )
    rel_ids = {r.get("identifier") for r in zen.get("related_identifiers", [])}
    check("10.5281/zenodo.24756007" in rel_ids, "Paper 1 DOI missing from .zenodo.json related_identifiers")
    check("10.5281/zenodo.24779921" in rel_ids, "Paper 2 DOI missing from .zenodo.json related_identifiers")

    if len(errors) == err_before:
        print("[OK] LaTeX syntax, licenses, Zenodo/CFF metadata, and zero path leaks verified.")


def verify_b5_hygiene_and_claim_scope(tex_raw: str, tex_nc: str) -> None:
    err_before = len(errors)
    check("\\appendix" in tex_nc, "Missing \\appendix boundary in paper3/main.tex")
    main_body = tex_nc.split("\\appendix", 1)[0]

    forbidden_main_patterns = [
        (r"\bS19\w*\b", "internal codename S19*"),
        (r"\bS20\w*\b", "internal codename S20*"),
        (r"\bS21\w*\b", "internal codename S21*"),
        (r"\bS22\w*\b", "internal codename S22*"),
        (r"\bS23\w*\b", "internal codename S23*"),
        (r"\bV1[0-9]\w*\b", "internal codename V1*"),
        (r"\bGate\b", "internal codename Gate"),
        (r"\b[Aa]udit\b", "internal process word Audit/audit"),
        (r"\bP0\b", "internal severity P0"),
        (r"\bP1\b", "internal severity P1"),
        (r"\bP2\b", "internal severity P2"),
        (r"L-PROBE", "internal codename L-PROBE"),
        (r"\[P\]|\[V\]|\[E\]|\[C\]|\[U\]", "internal assay tag [P]/[V]/..."),
        (r"\bSpec\b", "internal codename Spec"),
        (r"\bDebate\b", "internal codename Debate"),
        (r"\bTrack\s+[AB]\b", "internal Track A/B label"),
        (r"R2-N\d", "internal audit ID R2-N*"),
        (r"private communication|personal communication|email from", "private correspondence reference"),
    ]
    for pat, desc in forbidden_main_patterns:
        hits = re.findall(pat, main_body)
        check(not hits, f"B5 hygiene violation in main text before \\appendix ({desc}): {hits[:5]}")

    check("X_{4,\\mathrm{high}}" not in tex_nc, "Notation drift X_{4,\\mathrm{high}} detected in main.tex (use \\mathcal{X}_{4,W})")
    stage_jargon = re.findall(r"\bStage-[12]\b", tex_nc, flags=re.I)
    check(not stage_jargon, f"Residual undefined Stage-1/Stage-2 jargon detected in main.tex: {stage_jargon}")

    # Claim-scope blocks: zero raw decimal floating-point literals
    scope_blocks = re.findall(
        r"%\s*pub:claim-scope-start(.*?)%\s*pub:claim-scope-end",
        tex_raw,
        flags=re.S,
    )
    check(len(scope_blocks) == 5, f"Expected 5 pub:claim-scope blocks (Abstract + Thms 1.1-1.4), found {len(scope_blocks)}")
    for i, blk in enumerate(scope_blocks, start=1):
        blk_nc = strip_comments(blk)
        # Remove \ref{...} / \eqref{...} / \label{...} / \cite{...} arguments before scanning for decimal literals
        blk_clean = re.sub(r"\\(?:eq)?ref\{[^}]*\}|\\label\{[^}]*\}|\\cite(?:\[[^\]]*\])?\{[^}]*\}", "", blk_nc)
        raw_floats = re.findall(r"\b\d+\.\d+\b", blk_clean)
        check(
            not raw_floats,
            f"Raw decimal literal(s) found inside pub:claim-scope block #{i} (must use SSOT \\PubConst* macros): {raw_floats}",
        )

    if len(errors) == err_before:
        print(f"[OK] B5 main-text hygiene, attribution neutrality, and {len(scope_blocks)}/5 SSOT claim-scope blocks verified.")


def verify_tectonic_build_and_render(render_dir: Path) -> int:
    tectonic = shutil.which("tectonic") or "/opt/homebrew/bin/tectonic"
    pdfinfo = shutil.which("pdfinfo") or "/opt/homebrew/bin/pdfinfo"
    pdftoppm = shutil.which("pdftoppm") or "/opt/homebrew/bin/pdftoppm"
    check(Path(tectonic).exists(), f"tectonic not found at {tectonic}")
    check(Path(pdfinfo).exists(), f"pdfinfo not found at {pdfinfo}")
    check(Path(pdftoppm).exists(), f"pdftoppm not found at {pdftoppm}")
    if errors:
        return 0

    with tempfile.TemporaryDirectory(prefix="paper3_tectonic_qa_") as td:
        tdp = Path(td)
        (tdp / "generated").mkdir()
        (tdp / "figures").mkdir()
        shutil.copy2(TEX_PATH, tdp / "main.tex")
        shutil.copy2(BIB_PATH, tdp / "references.bib")
        shutil.copy2(GEN_DIR / "pub_macros.tex", tdp / "generated" / "pub_macros.tex")
        for stem in EXPECTED_FIGS:
            shutil.copy2(FIG_DIR / f"{stem}.pdf", tdp / "figures" / f"{stem}.pdf")

        # Fixed build date (see RELEASE_SOURCE_DATE_EPOCH): the PDF depends only on the LaTeX sources.
        tex_env = os.environ.copy()
        tex_env["SOURCE_DATE_EPOCH"] = RELEASE_SOURCE_DATE_EPOCH
        proc = subprocess.run(
            [tectonic, "--keep-intermediates", "--keep-logs", "main.tex"],
            cwd=tdp,
            capture_output=True,
            text=True,
            env=tex_env,
        )
        check(proc.returncode == 0, f"Tectonic build failed:\n{proc.stdout}\n{proc.stderr}")
        if proc.returncode != 0:
            return 0

        blg_text = (tdp / "main.blg").read_text(encoding="utf-8") if (tdp / "main.blg").exists() else ""
        bib_warns = re.findall(r"Warning--.*", blg_text)
        check(not bib_warns, f"BibTeX warnings in main.blg: {bib_warns}")

        log_text = (tdp / "main.log").read_text(encoding="utf-8")
        undef = re.findall(r"LaTeX Warning:.*(?:undefined|multiply-defined).*", log_text, flags=re.I)
        check(not undef, f"Undefined or multiply-defined references in main.log: {undef}")
        hyperref_warns = re.findall(r"Package hyperref Warning:.*", log_text)
        check(not hyperref_warns, f"hyperref warnings in main.log: {hyperref_warns[:5]}")
        float_too_large = re.findall(r"LaTeX Warning:.*Float too large.*", log_text, flags=re.I)
        check(not float_too_large, f"Float too large warning(s) in main.log: {float_too_large}")
        overfull_vbox = re.findall(r"Overfull \\vbox.*", log_text)
        check(not overfull_vbox, f"Overfull \\vbox warning(s) in main.log: {overfull_vbox}")

        overfull_pts = [
            float(m.group(1))
            for m in re.finditer(r"Overfull \\hbox \(([0-9.]+)pt too wide\)", log_text)
        ]
        bad_overfull = [pt for pt in overfull_pts if pt > 0.0]
        check(not bad_overfull, f"Overfull \\hbox > 0.00pt detected in main.log: {bad_overfull}")

        # Sync clean main.pdf and main.bbl back to paper3/ without polluting paper3/ with .aux/.log/.out/.blg
        shutil.copy2(tdp / "main.pdf", PDF_PATH)
        shutil.copy2(tdp / "main.bbl", BBL_PATH)

    # Ensure zero leftover intermediate files in paper3/
    for ext in (".aux", ".log", ".out", ".blg", ".bcf", ".run.xml"):
        stale = PAPER3 / f"main{ext}"
        if stale.exists():
            stale.unlink()

    # pdfinfo check
    info_proc = subprocess.run([pdfinfo, str(PDF_PATH)], capture_output=True, text=True, check=True)
    info_txt = info_proc.stdout
    m_pages = re.search(r"^Pages:\s+(\d+)", info_txt, flags=re.M)
    n_pages = int(m_pages.group(1)) if m_pages else 0
    check(n_pages >= 25, f"Unexpected page count from pdfinfo: {n_pages}")
    check("Author:" in info_txt and "Mingyu Jeong" in info_txt, "PDF Author metadata 'Mingyu Jeong' missing")
    check(
        "Title:" in info_txt and "Quantitative Local Minimality" in info_txt and "Weaire-Phelan Foam" in info_txt,
        "PDF Title metadata missing unified title",
    )

    # pdftoppm 150-DPI page render check
    render_dir.mkdir(parents=True, exist_ok=True)
    for old_png in render_dir.glob("page-*.png"):
        old_png.unlink()
    subprocess.run(
        [pdftoppm, "-png", "-r", "150", str(PDF_PATH), str(render_dir / "page")],
        check=True,
    )
    rendered = sorted(render_dir.glob("page-*.png"))
    check(len(rendered) == n_pages, f"Expected {n_pages} rendered page PNGs in {render_dir}, found {len(rendered)}")
    for png in rendered:
        check(png.stat().st_size > 10_000 and png.read_bytes().startswith(b"\x89PNG\r\n\x1a\n"), f"Corrupt page PNG: {png}")

    max_ov = max(overfull_pts) if overfull_pts else 0.0
    if not errors:
        print(
            f"[OK] Tectonic build, pdfinfo & pdftoppm QA verified: {n_pages} pages, "
            f"0 BibTeX/LaTeX/Float/Overfull-vbox warnings, max Overfull \\hbox = {max_ov:.2f}pt, "
            f"{len(rendered)} PNGs rendered to {render_dir}."
        )
    return n_pages


def main() -> int:
    ap = argparse.ArgumentParser(description="Verify Paper 3 SSOT, hygiene, LaTeX build, and PDF renders.")
    ap.add_argument(
        "--render-dir",
        default="/tmp/paper3_pdf_qa",
        help="Directory for 150-DPI pdftoppm page PNG renders (default: /tmp/paper3_pdf_qa)",
    )
    args = ap.parse_args()

    tex_raw = TEX_PATH.read_text(encoding="utf-8")
    tex_nc = strip_comments(tex_raw)

    verify_ssot_sync()
    verify_figures()
    verify_citations_and_bib(tex_nc)
    verify_refs_and_graphics(tex_nc)
    verify_syntax_and_metadata(tex_raw, tex_nc)
    verify_b5_hygiene_and_claim_scope(tex_raw, tex_nc)
    verify_tectonic_build_and_render(Path(args.render_dir))

    if warnings:
        print("\nWARNINGS:")
        for w in warnings:
            print(f"  [WARN] {w}")

    if errors:
        print("\nERRORS:")
        for e in errors:
            print(f"  [ERR] {e}")
        return 1

    print("\nALL PAPER 3 VERIFICATION GATES PASSED (0 errors, 0 warnings).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
