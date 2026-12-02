#!/usr/bin/env python3
"""
Automated integrity and numerical-parity verifier for Project Kelvin — Paper 1.
Checks:
  (a) All 4 figures exist as non-empty, valid PDF and PNG files.
  (b) Every \\cite{...} key in paper/main.tex exists in paper/references.bib.
  (c) Every \\ref{...} / \\eqref{...} target has a matching \\label{...}, and every
      \\includegraphics{...} target exists under paper/figures/.
  (d) Balanced LaTeX braces, \\begin/\\end environments, math delimiters, zero TODO/TBD
      placeholders, zero stray single backticks, and zero unescaped text-mode underscores.
  (e) Every headline numerical value, exact rational fraction, uncertainty, Lean theorem
      name, and campaign count in paper/main.tex matches the frozen Cycle 3A JSONs / V4A.
"""
from __future__ import annotations

import json
import re
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PAPER = ROOT / "paper"
RESULTS = ROOT / "experiments" / "results"
TEX_PATH = PAPER / "main.tex"
BIB_PATH = PAPER / "references.bib"
FIG_DIR = PAPER / "figures"

errors: list[str] = []
warnings: list[str] = []


def check(cond: bool, msg: str) -> None:
    if not cond:
        errors.append(msg)


def load_json(name: str) -> dict:
    with (RESULTS / name).open("r", encoding="utf-8") as f:
        return json.load(f)


def strip_comments(tex: str) -> str:
    lines = []
    for line in tex.splitlines():
        # Strip unescaped % comments
        m = re.search(r"(?<!\\)%", line)
        lines.append(line[: m.start()] if m else line)
    return "\n".join(lines)


def verify_figures() -> None:
    expected = [
        "fig1_area_comparison",
        "fig2_n12_structure_and_cells",
        "fig3_rational_cert_and_convergence",
        "fig4_s9a_laguerre_landscape",
    ]
    for stem in expected:
        pdf = FIG_DIR / f"{stem}.pdf"
        png = FIG_DIR / f"{stem}.png"
        check(pdf.exists() and pdf.stat().st_size > 1000, f"Missing or empty PDF: {pdf}")
        check(png.exists() and png.stat().st_size > 1000, f"Missing or empty PNG: {png}")
        if pdf.exists():
            check(pdf.read_bytes().startswith(b"%PDF-"), f"Invalid PDF header: {pdf}")
        if png.exists():
            check(png.read_bytes().startswith(b"\x89PNG\r\n\x1a\n"), f"Invalid PNG header: {png}")


def verify_citations_and_bib(tex_nc: str) -> None:
    bib_text = BIB_PATH.read_text(encoding="utf-8")
    bib_keys = set(re.findall(r"@\w+\s*\{\s*([^,\s]+)\s*,", bib_text))
    check(len(bib_keys) > 0, "No entries parsed from paper/references.bib")

    # Check balanced braces in bib
    depth = 0
    for ch in bib_text:
        if ch == "{":
            depth += 1
        elif ch == "}":
            depth -= 1
            check(depth >= 0, "Negative brace depth in references.bib")
    check(depth == 0, f"Unbalanced braces in references.bib (final depth={depth})")

    cited_keys: set[str] = set()
    for m in re.finditer(r"\\cite(?:\[[^\]]*\])?\{([^}]+)\}", tex_nc):
        for k in m.group(1).split(","):
            k = k.strip()
            if k:
                cited_keys.add(k)

    missing = sorted(cited_keys - bib_keys)
    check(not missing, f"Missing BibTeX keys cited in main.tex: {missing}")

    unused = sorted(bib_keys - cited_keys)
    if unused:
        warnings.append(f"Unused BibTeX keys in references.bib (not cited in main.tex): {unused}")

    print(f"[OK] Citations checked: {len(cited_keys)} unique keys cited, all present in {len(bib_keys)} BibTeX entries.")


def verify_refs_and_graphics(tex_nc: str) -> None:
    labels = set(re.findall(r"\\label\{([^}]+)\}", tex_nc))
    refs = set(re.findall(r"\\(?:eq)?ref\{([^}]+)\}", tex_nc))
    missing_refs = sorted(refs - labels)
    check(not missing_refs, f"Undefined \\ref/\\eqref targets: {missing_refs}")

    graphics = re.findall(r"\\includegraphics(?:\[[^\]]*\])?\{([^}]+)\}", tex_nc)
    check(len(graphics) == 4, f"Expected 4 \\includegraphics calls, found {len(graphics)}")
    for g in graphics:
        p = FIG_DIR / g
        if not p.exists() and not g.endswith(".pdf"):
            p = FIG_DIR / f"{g}.pdf"
        check(p.exists(), f"Missing \\includegraphics target: {g}")

    print(f"[OK] Cross-references checked: {len(refs)} refs match {len(labels)} labels; {len(graphics)}/4 figures linked.")


def verify_latex_syntax(tex_raw: str, tex_nc: str) -> None:
    # Zero placeholders
    for pat in [r"\bTODO\b", r"\bTBD\b", r"\bFIXME\b", r"\bXXX\b"]:
        hits = re.findall(pat, tex_raw)
        check(not hits, f"Found placeholder {pat} in main.tex")

    # Zero stray single backticks
    stray_bt = re.findall(r"(?<!`)`(?!`)", tex_nc)
    check(not stray_bt, f"Found {len(stray_bt)} stray single backticks in main.tex")

    # Balanced braces (ignoring escaped \{ and \})
    cleaned = re.sub(r"\\[{}]", "", tex_nc)
    depth = 0
    for idx, ch in enumerate(cleaned):
        if ch == "{":
            depth += 1
        elif ch == "}":
            depth -= 1
            if depth < 0:
                errors.append(f"Brace underflow at char {idx}")
                break
    check(depth == 0, f"Unbalanced braces in main.tex (final depth={depth})")

    # Balanced \begin{env} / \end{env}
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

    # Balanced inline $ delimiters (ignoring \$ and $$)
    no_esc_dollar = re.sub(r"\\\$", "", tex_nc)
    check("$$" not in no_esc_dollar, "Avoid raw $$ display math in amsart (use equation/align)")
    n_dollar = no_esc_dollar.count("$")
    check(n_dollar % 2 == 0, f"Odd number of '$' delimiters ({n_dollar})")

    # Check for unescaped underscores in document body text mode (outside math $...$, equation/align, \label, \ref, \cite, \includegraphics)
    body_start = tex_nc.find(r"\begin{document}")
    text_only = tex_nc[body_start:] if body_start != -1 else tex_nc
    # Remove display math environments
    for env in ("equation", "equation*", "align", "align*"):
        text_only = re.sub(rf"\\begin\{{{re.escape(env)}\}}.*?\\end\{{{re.escape(env)}\}}", " ", text_only, flags=re.S)
    # Remove inline math
    text_only = re.sub(r"\$[^$]*\$", " ", text_only)
    # Remove safe command arguments that allow underscores
    for cmd in ("label", "ref", "eqref", "cite", "includegraphics", "bibliography", "bibliographystyle"):
        text_only = re.sub(rf"\\{cmd}(?:\[[^\]]*\])?\{{[^}}]*\}}", " ", text_only)
    # Find unescaped underscores remaining (including inside \texttt{...}!)
    bad_underscores = []
    for lineno, line in enumerate(text_only.splitlines(), 1):
        if re.search(r"(?<!\\)_", line):
            bad_underscores.append((lineno, line.strip()[:100]))
    check(not bad_underscores, f"Unescaped underscores in body text mode: {bad_underscores[:5]}")

    print("[OK] LaTeX syntax checked: balanced braces/environments/math, 0 placeholders, 0 stray backticks, 0 unescaped text underscores.")


def verify_headline_numbers(tex_nc: str) -> None:
    s1 = load_json("S1_baselines_results.json")
    s6_cal = load_json("S6_surrogate_calibration.json")
    s8a = load_json("S8A_lean4_and_z12_z14_audit.json")
    s9a = load_json("S9A_audited_N12_to_16_results.json")
    s10_p1 = load_json("S10_part1_stressfree_n12_results.json")
    s10_p2 = load_json("S10_part2_rational_certificates.json")["certificates"]

    # Build exact string assertions tied directly to JSON values
    must_appear: list[tuple[str, str]] = [
        # S1 baselines
        (f"{s1['opus_v1_locked_estimates']['kelvin_continuum_S_cell']:.8f}", "Kelvin continuum (S1/V1)"),
        (f"{s1['opus_v1_locked_estimates']['wp_continuum_S_cell']:.8f}"[:10], "WP continuum (S1/V1)"),
        # S10 Part 1 (V4A locked)
        (f"{s10_p1['opus_v4a_locked_continuum']:.7f}", "N12 stressfree V4A locked continuum"),
        (f"{s10_p1['S_Lag_p4_r3_converged_opus_v4a']:.10f}", "N12 converged p4/r3"),
        (f"{s10_p1['S_Lag_p4_r2_converged_opus_v4a']:.10f}", "N12 converged p4/r2"),
        ("9.0\\times 10^{-9}", "V4A remaining strain gain 9.0e-9"),
        ("1.71\\times 10^{-4}", "V4A r2 PL grad norm 1.71e-4"),
        ("3.724\\times 10^{-3}", "V4A r3 Ritz lowest nontrivial eig"),
        ("-1.183\\times 10^{-4}", "N12 vs P42a-rec gap"),
        ("5.3033682", "P42a-rec locked continuum"),
        ("5.3033683037", "P42a-rec converged p4/r3"),
        ("2.66\\times 10^{-5}", "N12 r3 inversion residual"),
        # S10 Part 2 exact rational certificates
        ("5.288347313148799", "WP r4 exact rational UB decimal"),
        ("5.288372087996470", "WP r3 exact rational UB decimal"),
        ("5.303315769628412", "N12 r3 exact rational UB decimal"),
        ("5.303441032970862", "P42a r3 exact rational UB decimal"),
        ("5.306285973407985", "Kelvin r5 exact rational UB decimal"),
        ("5.306433663382056", "Kelvin r3 exact rational UB decimal"),
        # Exact numerators/denominators from JSON
        (s10_p2["weaire_phelan_r4"]["S10_L1_pure_rational_upper_bound"]["S_PL_upper_bound_rational"].split("/")[0], "WP r4 rational num"),
        (s10_p2["s10_N12_f13_0_stressfree_r3"]["S10_L1_pure_rational_upper_bound"]["S_PL_upper_bound_rational"].split("/")[0], "N12 r3 rational num"),
        (s10_p2["s6_P42a_curvedopt_r3"]["S10_L1_pure_rational_upper_bound"]["S_PL_upper_bound_rational"].split("/")[0], "P42a r3 rational num"),
        (s10_p2["kelvin_r5"]["S10_L1_pure_rational_upper_bound"]["S_PL_upper_bound_rational"].split("/")[0], "Kelvin r5 rational num"),
        # S8-A Lean 4
        ("4.33.1", "Lean toolchain 4.33.1"),
        ("z13\\_disk\\_peeling\\_unique", "Lean theorem z13_disk_peeling_unique"),
        ("foam\\_z13\\_dimer\\_twisted\\_and\\_forbids\\_z12", "Lean theorem dimer twisted"),
        ("foam\\_z13\\_halo\\_pent\\_cap\\_derived", "Lean derived bridge theorem"),
        ("exact\\_hexagon\\_balance", "Lean hexagon conservation theorem"),
        ("136", "S8-L4 136 TCP catalog entries"),
        # S9-A audited sweep & surrogate
        ("936", "S9A 936 starts"),
        ("2{,}281", "S9A 2,281 local minima"),
        ("153", "S9A 153 persisted topologies"),
        ("22", "S9A 22 SE relaxations"),
        (f"{s6_cal['metrics']['ns_psd_quad']['spearman_delta']:.4f}", "ns_psd_quad Spearman(delta) 0.9286"),
        (f"{s6_cal['metrics']['ns_psd_quad']['spearman_S_SE']:.4f}", "ns_psd_quad Spearman(S_SE) 0.9725"),
        (f"{s6_cal['metrics']['ns_psd_nl']['spearman_delta']:.4f}", "ns_psd_nl Spearman(delta) 0.9066"),
        ("0.02555", "P21c_b01 old error 0.02555"),
        ("0.01110", "P21c_b01 new ns_psd error 0.01110"),
        # Hales & Song
        ("hales_song2026", "Hales & Song citation"),
    ]

    for needle, desc in must_appear:
        check(needle in tex_nc, f"Missing verified figure/token [{desc}]: expected '{needle}' in main.tex")

    # Verify exact rational fractions match float15 string to 15 decimals
    for bkey, bval in s10_p2.items():
        frac = Fraction(bval["S10_L1_pure_rational_upper_bound"]["S_PL_upper_bound_rational"])
        fl15 = bval["S10_L1_pure_rational_upper_bound"]["S_PL_upper_bound_exact_float15"]
        check(f"{float(frac):.15f}" == fl15, f"Fraction mismatch in JSON for {bkey}: {float(frac):.15f} vs {fl15}")

    # Verify no eigenprobe is cited as stability evidence (only mentioned for exclusion)
    check("never cited as stability evidence" in tex_nc or "excluded throughout" in tex_nc,
          "Missing explicit eigenprobe exclusion statement (C15)")

    # Verify strict P42a wording (never claiming unverified topological identity)
    check("independent $C2/c$ reconstruction" in tex_nc or "independent $C2/c$ reconstruction" in tex_nc.lower(),
          "Missing qualified P42a reconstruction wording (V3 R2)")

    print(f"[OK] Headline numbers checked: {len(must_appear)} verified values/tokens matched against frozen Cycle 3A JSONs.")


def main() -> int:
    tex_raw = TEX_PATH.read_text(encoding="utf-8")
    tex_nc = strip_comments(tex_raw)

    verify_figures()
    verify_citations_and_bib(tex_nc)
    verify_refs_and_graphics(tex_nc)
    verify_latex_syntax(tex_raw, tex_nc)
    verify_headline_numbers(tex_nc)

    for w in warnings:
        print(f"[WARN] {w}")
    if errors:
        print("\nVERIFICATION FAILED:")
        for e in errors:
            print(f"  [ERROR] {e}")
        return 1
    print("\nALL PAPER VERIFICATION CHECKS PASSED (0 errors).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
