#!/usr/bin/env python3
"""
Deterministic Zenodo v1.0.0 release package builder for Project Kelvin — Paper 3.

Builds under paper3/release/:
  1. Paper3_WeairePhelan_LocalMinimality_v1.0.0.pdf
  2. Paper3_LaTeX_Source_v1.0.0.tar.gz          (mtime=0, CC-BY-4.0)
  3. Paper3_Verification_Certificates_v1.0.0.tar.gz (mtime=0, Apache-2.0 code + CC-BY-4.0 docs)
  4. SHA256SUMS.md
  5. hexagon/Paper3_Hexagon_pdfLaTeX_Source_v1.0.0.zip (separate submission source)

Guarantees:
  - Runs paper3/scripts/verify_paper3.py prior to packaging (unless --skip-verify).
  - Enforces mtime=0, uid=0, gid=0, uname="", gname="", sorted archive paths, and gzip mtime=0.
  - Excludes internal review records, *.so, __pycache__, and all local build temporaries.
  - Verifies bit-for-bit tarball determinism across two independent builds.
  - Smoke-tests isolated Tectonic compilation of Paper3_LaTeX_Source_v1.0.0.tar.gz and
    isolated SSOT certificate chain verification inside Paper3_Verification_Certificates_v1.0.0.tar.gz.
  - Erratum E1 (docs/specs/S20v2_A1_amendment_log.md, "E1 implementation decision"): the amendment
    log is shipped byte for byte; the six pre-registered specifications listed in its table are
    never modified on disk and enter the verification archive as marked, reversible "E1 reading
    copies" built in memory (see the E1 section below; `--check-e1` runs only those checks).
  - Round R3 (docs/specs/S20v2_A1_R3_shifted_ray_enclosures.md, check 5): after the E1 checks, a
    separate "R3 export projection" masks three spans of non-scientific local metadata in the export
    copies of two of those specifications (see the R3 section below). The masked bytes are not
    distributed; both forms are pinned by SHA-256.
  - Reproducible PDF: every Tectonic run of the release pipeline uses the fixed SOURCE_DATE_EPOCH
    below (`RELEASE_SOURCE_DATE_EPOCH`).
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import io
import os
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import zipfile
from pathlib import Path

sys.dont_write_bytecode = True

PAPER3 = Path(__file__).resolve().parents[1]
ROOT = PAPER3.parent
RELEASE = PAPER3 / "release"

PDF_ASSET_NAME = "Paper3_WeairePhelan_LocalMinimality_v1.0.0.pdf"
LATEX_TAR_NAME = "Paper3_LaTeX_Source_v1.0.0.tar.gz"
VERIF_TAR_NAME = "Paper3_Verification_Certificates_v1.0.0.tar.gz"
SHA_MANIFEST_NAME = "SHA256SUMS.md"
# Fixed build date of every Tectonic compilation of the release pipeline (verify_paper3.py, the isolated
# compile smoke test below, stamp_doi.py): the PDF then depends only on the LaTeX sources.
RELEASE_SOURCE_DATE_EPOCH = "1797100525"

FIG_PDFS = [
    "fig1_a15_geometry.pdf",
    "fig2_spectral_coercivity.pdf",
    "fig3_nonlinear_gauge_and_crosscheck.pdf",
    "fig4_l1_calibration_and_selection.pdf",
]

FIG_PNGS = [
    "fig1_a15_geometry.png",
    "fig2_spectral_coercivity.png",
    "fig3_nonlinear_gauge_and_crosscheck.png",
    "fig4_l1_calibration_and_selection.png",
]


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def build_deterministic_tar_gz_bytes(
    entries: list[tuple[Path, str, int]], payloads: dict[str, bytes] | None = None
) -> bytes:
    """
    Build a deterministic POSIX USTAR .tar.gz in memory with mtime=0, uid=0, gid=0,
    empty uname/gname, and lexicographically sorted archive member names.
    `payloads` maps archive member names to in-memory bytes that replace the bytes of the source
    file (used only for the E1 reading copies of the verification archive).
    """
    payloads = payloads or {}
    unknown = set(payloads) - {arcname for _, arcname, _ in entries}
    if unknown:
        raise ValueError(f"In-memory payload(s) without archive entry: {sorted(unknown)}")
    seen: set[str] = set()
    sorted_entries = sorted(entries, key=lambda item: item[1])
    for src, arcname, _ in sorted_entries:
        if not src.exists():
            raise FileNotFoundError(f"Missing required release input file: {src}")
        if arcname in seen:
            raise ValueError(f"Duplicate archive member path: {arcname}")
        seen.add(arcname)
        lower_arc = arcname.lower()
        if "audit/" in lower_arc or "prepub_audit" in lower_arc or "verifications/" in lower_arc:
            raise RuntimeError(f"Policy violation: audit/verification artifact attempted to enter release archive: {arcname}")
        if arcname.endswith((".so", ".pyc", ".pyo")) or "__pycache__" in arcname:
            raise RuntimeError(f"Policy violation: binary/cache artifact attempted to enter release archive: {arcname}")

    buf = io.BytesIO()
    with gzip.GzipFile(filename="", mode="wb", fileobj=buf, mtime=0) as gz_f:
        with tarfile.open(fileobj=gz_f, mode="w", format=tarfile.USTAR_FORMAT) as tf:
            for src, arcname, mode in sorted_entries:
                raw = payloads[arcname] if arcname in payloads else src.read_bytes()
                ti = tarfile.TarInfo(name=arcname)
                ti.size = len(raw)
                ti.mtime = 0
                ti.uid = 0
                ti.gid = 0
                ti.uname = ""
                ti.gname = ""
                ti.mode = mode
                ti.type = tarfile.REGTYPE
                tf.addfile(ti, io.BytesIO(raw))
    return buf.getvalue()


# ----------------------------------------------------------------------------------------------
# Erratum E1 reading copies (docs/specs/S20v2_A1_amendment_log.md, "E1 implementation decision")
# ----------------------------------------------------------------------------------------------
# The interval layer runs at mp.iv.dps = 50, i.e. mp.iv.prec == 169 bits.  Six pre-registered
# specifications still carry the superseded three-digit label quoted in erratum E1 of the log.
# Those source files are never edited.  The verification archive ships, at the same paths, marked
# reading copies built in memory:  header (4 lines) + body, where the body equals the original
# except that the three digits immediately before the case-insensitive "-bit" suffix are replaced.
# Removing the header and restoring the digits recovers the original bytes (checked by SHA-256).
# Original SHA-256 digests and substitution counts are read from the table of the log itself.
# The superseded label is never spelled out in this file; it is derived arithmetically.
E1_LOG_REL = "docs/specs/S20v2_A1_amendment_log.md"
E1_LOG_SHA256 = "2ba966d82376a4350095d086c1c7cc67faa0f9e738830d6aa493c3042986d3eb"
E1_SPEC_BY_LABEL = {
    "S20v2 A1": "docs/specs/S20v2_A1_exact_subthreshold_corner_basis_amendment.md",
    "S20v3": "docs/specs/S20v3_certified_curved_a15_hanzawa_quotient_theorem.md",
    "S20v4": "docs/specs/S20v4_certified_curved_a15_diffeo_smooth_collar_theorem.md",
    "S21 stage 0": "docs/specs/S21_stage0_operator_identity_coercivity_and_gmt_gap.md",
    "S22": "docs/specs/S22_stage1_nonlinear_local_minimality.md",
    "S23": "docs/specs/S23_stage2_3_l1_local_minimality.md",
}
E1_NEW_DIGITS = b"169"
E1_OLD_DIGITS = str(int(E1_NEW_DIGITS) - 3).encode("ascii")
_E1_SUFFIX = rb"(?=-bit)"
E1_FORWARD_RE = re.compile(rb"(?<![0-9])" + E1_OLD_DIGITS + _E1_SUFFIX, re.IGNORECASE)
E1_REVERSE_RE = re.compile(rb"(?<![0-9])" + E1_NEW_DIGITS + _E1_SUFFIX, re.IGNORECASE)
# Loose form of the superseded label (any case, TeX math delimiters, space / hyphen / no separator),
# used for the literal Gate G9 scan of every shipped text file.
E1_OBSOLETE_LABEL_RE = re.compile(
    rb"(?<![0-9.])" + E1_OLD_DIGITS + rb"[^0-9A-Za-z]{0,3}bit", re.IGNORECASE
)
E1_HEADER_END = b"<!-- END OF E1 READING-COPY HEADER -->"
E1_TEXT_SUFFIXES = (
    ".py", ".sh", ".c", ".h", ".md", ".tex", ".bib", ".bbl", ".json", ".cff", ".txt",
)
E1_TEXT_BASENAMES = ("LICENSE-CODE", "LICENSE-PAPER", "NOTICE")


def e1_table_from_log(log_bytes: bytes) -> dict[str, tuple[str, int]]:
    """Read {spec path: (original SHA-256, number of E1 substitutions)} from the log's table."""
    if sha256_bytes(log_bytes) != E1_LOG_SHA256:
        raise RuntimeError(
            f"E1: {E1_LOG_REL} SHA-256 mismatch: expected {E1_LOG_SHA256}, got {sha256_bytes(log_bytes)}"
        )
    table: dict[str, tuple[str, int]] = {}
    row_re = re.compile(r"^\| ([^|`]+?) \| `([0-9a-f]{64})` \| ([0-9]+) \|$")
    for line in log_bytes.decode("utf-8").splitlines():
        m = row_re.match(line)
        if not m:
            continue
        label = m.group(1)
        if label not in E1_SPEC_BY_LABEL:
            raise RuntimeError(f"E1: unknown specification label in the amendment log table: {label!r}")
        rel = E1_SPEC_BY_LABEL[label]
        if rel in table:
            raise RuntimeError(f"E1: duplicate specification row in the amendment log table: {label!r}")
        table[rel] = (m.group(2), int(m.group(3)))
    if set(table) != set(E1_SPEC_BY_LABEL.values()):
        raise RuntimeError("E1: the amendment log table does not list exactly the six expected specifications")
    return table


def e1_header(rel: str, orig_sha: str, count: int) -> bytes:
    """The four-line header of a reading copy (one quoted paragraph, blank, end marker, blank)."""
    text = (
        "> **E1 READING COPY — not the pre-registered source file.** This file is distributed in the "
        f"verification archive at the path of the pre-registered specification `{rel}`, whose original "
        f"bytes have SHA-256 `{orig_sha}` and are preserved unmodified in the project repository. "
        "Following erratum E1 and the \"E1 implementation decision\" of "
        f"`{E1_LOG_REL}`, the interval-precision label was corrected at {count} place(s) in the body "
        "below: only the three digits immediately before the \"-bit\" suffix were replaced (new value "
        f"{E1_NEW_DIGITS.decode('ascii')}, the significand precision `mp.iv.prec` given by `mp.iv.dps = 50`; the "
        "superseded value is the one quoted in erratum E1 of that log). Every other byte of the body, "
        "including every historical SHA-256 pin, is unchanged, so line numbers of the original are "
        "shifted by four here. Deleting this header (four lines, through the blank line after the end "
        f"marker) and restoring the superseded digits at those {count} place(s) reproduces the original "
        "file bit for bit; `paper3/scripts/build_release_packages.py --check-e1` verifies this."
    )
    return text.encode("utf-8") + b"\n\n" + E1_HEADER_END + b"\n\n"


def e1_reading_copy(rel: str, raw: bytes, orig_sha: str, count: int) -> bytes:
    """
    Return the E1 reading copy of the specification `rel`.  `raw` is either the pre-registered
    original (SHA-256 == orig_sha) or an already built reading copy (re-packaging from an extracted
    verification archive); anything else is an error.  Checks: original SHA-256, substitution count,
    absence of the new label in the original (so that the reversal is unambiguous), exact reversal,
    absence of the superseded label in the result, and idempotence.
    """
    header = e1_header(rel, orig_sha, count)
    if sha256_bytes(raw) == orig_sha:
        orig = raw
    else:
        if not raw.startswith(header):
            raise RuntimeError(f"E1: {rel} is neither the pre-registered original nor its E1 reading copy")
        orig, n_back = E1_REVERSE_RE.subn(E1_OLD_DIGITS, raw[len(header):])
        if n_back != count or sha256_bytes(orig) != orig_sha:
            raise RuntimeError(f"E1: {rel}: reversal of the shipped reading copy does not recover the original")
    if E1_REVERSE_RE.search(orig):
        raise RuntimeError(f"E1: {rel}: the original already contains the corrected label; reversal would be ambiguous")
    body, n_fwd = E1_FORWARD_RE.subn(E1_NEW_DIGITS, orig)
    if n_fwd != count:
        raise RuntimeError(f"E1: {rel}: {n_fwd} substitutions, the amendment log records {count}")
    if len(body) != len(orig) or sum(a != b for a, b in zip(body, orig)) != count:
        raise RuntimeError(f"E1: {rel}: the body differs from the original by more than {count} single digits")
    copy = header + body
    back, n_back = E1_REVERSE_RE.subn(E1_OLD_DIGITS, copy[len(header):])
    if n_back != count or back != orig or sha256_bytes(back) != orig_sha:
        raise RuntimeError(f"E1: {rel}: header removal + digit reversal does not recover the original SHA-256")
    if E1_OBSOLETE_LABEL_RE.search(copy):
        raise RuntimeError(f"E1: {rel}: the superseded label survives in the reading copy")
    if orig is not raw and copy != raw:
        raise RuntimeError(f"E1: {rel}: re-packaging the shipped reading copy is not idempotent")
    return copy


def e1_reading_copies(root: Path | None = None) -> dict[str, bytes]:
    """In-memory E1 reading copies {archive path: bytes} for the verification archive."""
    root = ROOT if root is None else root
    table = e1_table_from_log((root / E1_LOG_REL).read_bytes())
    return {
        rel: e1_reading_copy(rel, (root / rel).read_bytes(), sha, count)
        for rel, (sha, count) in sorted(table.items())
    }


# ----------------------------------------------------------------------------------------------
# R3 export projection (docs/specs/S20v2_A1_R3_shifted_ray_enclosures.md, check 5)
# ----------------------------------------------------------------------------------------------
# Two of the six specifications carry non-scientific local metadata of the workspace in which they
# were sealed. After ALL E1 checks of the six reading copies have passed, the export copies of these
# two files are projected once more: each listed span is replaced by a fixed marker. Nothing else
# changes; no scientific text and no historical SHA-256 pin is touched. This projection is NOT
# reversible from the distributed files: the masked bytes are not shipped, in any form, and this
# file does not contain them (the spans are located by line number and by the structure of the
# line). Their only public trace is the SHA-256 digest of the unmasked forms (the original, in the
# sealed amendment log, and the E1 reading copy, pinned below), which does not allow to compute
# them. With the pre-registered original at hand (project repository) the builder checks that
# putting the held bytes back reproduces the E1 reading copy bit for bit, and thereby the original.
# Both forms are pinned:
#   "e1"     the E1 reading copy (reversible to the pre-registered original; not distributed),
#   "public" the export copy shipped in the verification archive.
# An input file with the public digest is accepted as it is (re-packaging an extracted archive);
# any other input must be the original or its E1 reading copy, so a modified export copy is rejected.
R3_SPEC_REL = "docs/specs/S20v2_A1_R3_shifted_ray_enclosures.md"
R3_MASK = b"[masked in the public export]"
R3_HEADER_END = b"<!-- END OF R3 EXPORT-PROJECTION HEADER -->"
E1_HEADER_LINES = 4
R3_HEADER_LINES = 4
# {specification: [(line of the pre-registered original, pattern (kept prefix)(masked span)(kept suffix), kind)]}
R3_PROJECTION = {
    "docs/specs/S22_stage1_nonlinear_local_minimality.md": [
        (96, re.compile(rb"^(- \*\*Execution Owner \(`)([^`\n]+)(` Rule [0-9]+\):\*\*)"), "label of a local instruction document"),
        (97, re.compile(rb"(`dispatch:)([^`\n]+)(`)"), "dispatch identifier"),
    ],
    "docs/specs/S23_stage2_3_l1_local_minimality.md": [
        (5, re.compile(rb"^(- \*\*Workspace / Branch:\*\* `)([^`\n]+)(`)"), "absolute workspace path"),
    ],
}
R3_PINS = {
    "docs/specs/S22_stage1_nonlinear_local_minimality.md": {
        "e1": "1a64451928749ede8f95d6e0c1bbcc9c2f60b1a219c13220d32fd36e22dd119f",
        "public": "3a7e66ba65a08d8843388e85a85964d7b65baf991ae58cb93613609ea0d80390",
    },
    "docs/specs/S23_stage2_3_l1_local_minimality.md": {
        "e1": "a18213b2449745da9b31fc7499073e4776af4a882fc68ece63ff7f134059fb93",
        "public": "4228fb7a4697df142be5a2828a1590e9738a9c78ca70fe769c75a7e36cb6ccab",
    },
}
# Generic forms of local workspace metadata that must not occur in any shipped text member.
R3_LEAK_RES = (
    re.compile(rb"/" + rb"Users/[A-Za-z0-9_.-]+"),
    re.compile(rb"/" + rb"home/[A-Za-z0-9_.-]+/"),
    re.compile(rb"\bctx_[0-9a-f]{6,}"),
    re.compile(rb"\b(?:task|run|session)_[0-9a-f]{8,}"),
)


def r3_header(rel: str, e1_sha: str) -> bytes:
    """The four-line header of an R3 export copy (one quoted paragraph, blank, end marker, blank)."""
    spans = "; ".join(f"line {ln} of the original ({kind})" for ln, _rx, kind in R3_PROJECTION[rel])
    n = len(R3_PROJECTION[rel])
    text = (
        "> **R3 EXPORT COPY (privacy projection) — neither the pre-registered source file nor its complete E1 "
        f"reading copy.** This file is distributed in the verification archive at the path of the pre-registered "
        f"specification `{rel}`. It is the E1 reading copy described by the second header below, in which {n} "
        f"span(s) of non-scientific local metadata were replaced by the marker `{R3_MASK.decode('ascii')}`: {spans}. "
        "No other byte of the reading copy was changed: no scientific text, no number and no historical SHA-256 pin. "
        f"This projection is defined in `{R3_SPEC_REL}` (check 5) and is separate from erratum E1. "
        "The masked bytes are not distributed, and the public files contain no encoding from which they could be "
        "recomputed: their only public trace is the SHA-256 digest of the unmasked forms. The statement of "
        "the second header, that removing it and restoring the digits reproduces the original bit for bit, therefore "
        f"applies to the unmasked E1 reading copy (SHA-256 `{e1_sha}`), which is held together with the "
        "pre-registered original in the project repository, and not to this export copy. With the original at "
        "hand, `paper3/scripts/build_release_packages.py` verifies that putting the held bytes back into this file "
        "reproduces that reading copy; without it, the script verifies this file against its pinned SHA-256 "
        "(listed in `paper3/supplement/REPRODUCIBILITY.md`). Line numbers of the original are shifted by "
        f"{E1_HEADER_LINES + R3_HEADER_LINES} in this file."
    )
    return text.encode("utf-8") + b"\n\n" + R3_HEADER_END + b"\n\n"


def r3_project(rel: str, e1_copy: bytes) -> tuple[bytes, list[bytes]]:
    """Export copy of an E1 reading copy and the list of the masked byte strings (kept in memory only)."""
    if R3_MASK in e1_copy or R3_HEADER_END in e1_copy:
        raise RuntimeError(f"R3: {rel}: the reading copy already contains the export marker")
    lines = e1_copy.split(b"\n")
    out = list(lines)
    held: list[bytes] = []
    for line_no, rx, kind in R3_PROJECTION[rel]:
        i = line_no - 1 + E1_HEADER_LINES
        new, n = rx.subn(lambda m: m.group(1) + R3_MASK + m.group(3), lines[i])
        if n != 1:
            raise RuntimeError(f"R3: {rel}: line {line_no} of the original does not carry exactly one {kind}")
        held.append(rx.search(lines[i]).group(2))
        out[i] = new
    body = b"\n".join(out)
    changed = [i for i, (a, b) in enumerate(zip(lines, out)) if a != b]
    if changed != sorted(ln - 1 + E1_HEADER_LINES for ln, _rx, _kind in R3_PROJECTION[rel]) or len(out) != len(lines):
        raise RuntimeError(f"R3: {rel}: the projection changed lines other than the declared ones")
    if body.count(R3_MASK) != len(R3_PROJECTION[rel]):
        raise RuntimeError(f"R3: {rel}: unexpected number of export markers")
    pub = r3_header(rel, sha256_bytes(e1_copy)) + body
    for value in held:
        if value in pub:
            raise RuntimeError(f"R3: {rel}: a masked span survives elsewhere in the export copy")
    if r3_unmask(rel, pub, held) != e1_copy:
        raise RuntimeError(f"R3: {rel}: putting the held bytes back does not reproduce the E1 reading copy")
    return pub, held


def r3_unmask(rel: str, pub: bytes, held: list[bytes]) -> bytes:
    """Inverse of `r3_project` given the held byte strings (local verification only)."""
    header_end = R3_HEADER_END + b"\n\n"
    if pub.count(header_end) != 1:
        raise RuntimeError(f"R3: {rel}: export header not found exactly once")
    body = pub[pub.index(header_end) + len(header_end):]
    lines = body.split(b"\n")
    if len(held) != len(R3_PROJECTION[rel]):
        raise RuntimeError(f"R3: {rel}: wrong number of held spans")
    for (line_no, _rx, _kind), value in zip(R3_PROJECTION[rel], held):
        i = line_no - 1 + E1_HEADER_LINES
        if lines[i].count(R3_MASK) != 1:
            raise RuntimeError(f"R3: {rel}: line {line_no} of the original does not carry exactly one export marker")
        lines[i] = lines[i].replace(R3_MASK, value)
    return b"\n".join(lines)


def r3_export_copy(rel: str, raw: bytes, orig_sha: str, count: int) -> tuple[bytes, list[bytes] | None]:
    """
    Export copy of a specification listed in R3_PROJECTION, from the bytes found on disk.
      * `raw` has the pinned public digest (extracted verification archive): returned unchanged; the
        E1 reversal cannot be checked without the original (second value None).
      * otherwise `raw` must be the pre-registered original or its E1 reading copy: ALL E1 checks run
        first (`e1_reading_copy`), then the projection, and both pinned digests are compared.
    Any other input (for instance an export copy that was modified) is rejected.
    """
    pins = R3_PINS[rel]
    if sha256_bytes(raw) == pins["public"]:
        if not raw.startswith(r3_header(rel, pins["e1"])) or raw.count(R3_MASK) != len(R3_PROJECTION[rel]) + 1:
            raise RuntimeError(f"R3: {rel}: pinned export copy with an unexpected structure")
        return raw, None
    try:
        e1_copy = e1_reading_copy(rel, raw, orig_sha, count)
    except RuntimeError as exc:
        raise RuntimeError(f"R3: {rel} is neither the pinned export copy, the pre-registered original nor its "
                           f"E1 reading copy ({exc})") from None
    if sha256_bytes(e1_copy) != pins["e1"]:
        raise RuntimeError(f"R3: {rel}: the E1 reading copy does not have the pinned SHA-256")
    pub, held = r3_project(rel, e1_copy)
    if sha256_bytes(pub) != pins["public"]:
        raise RuntimeError(f"R3: {rel}: the export copy does not have the pinned SHA-256 ({sha256_bytes(pub)})")
    return pub, held


def export_copies(root: Path | None = None) -> tuple[dict[str, bytes], dict[str, list[bytes] | None]]:
    """
    In-memory copies {archive path: bytes} of the six specifications as shipped in the verification
    archive: E1 reading copies, and for the specifications of R3_PROJECTION the R3 export copies.
    Second value: {specification: held masked byte strings, or None when only the export copy is at hand}.
    """
    root = ROOT if root is None else root
    table = e1_table_from_log((root / E1_LOG_REL).read_bytes())
    if not set(R3_PROJECTION) <= set(table):
        raise RuntimeError("R3: a projected specification is not one of the six E1 specifications")
    out: dict[str, bytes] = {}
    held: dict[str, list[bytes] | None] = {}
    for rel, (sha, count) in sorted(table.items()):
        raw = (root / rel).read_bytes()
        if rel in R3_PROJECTION:
            out[rel], held[rel] = r3_export_copy(rel, raw, sha, count)
        else:
            out[rel] = e1_reading_copy(rel, raw, sha, count)
    return out, held


def e1_is_text_member(arcname: str) -> bool:
    return arcname.endswith(E1_TEXT_SUFFIXES) or arcname.rsplit("/", 1)[-1] in E1_TEXT_BASENAMES


def e1_check(root: Path | None = None, verbose: bool = True) -> dict[str, bytes]:
    """
    Standalone check (`--check-e1`). With the pre-registered originals (or their E1 reading copies) on
    disk: build the six E1 reading copies with all E1 checks, print their digests, then build the R3
    export copies of the projected specifications and compare both pinned digests. In an extracted
    verification archive the projected specifications are present as export copies only: they are
    compared with their pinned public digest, and the four other reading copies are checked as before.
    Returns the copies as shipped in the verification archive.
    """
    root = ROOT if root is None else root
    table = e1_table_from_log((root / E1_LOG_REL).read_bytes())
    only_public = {rel for rel in R3_PROJECTION if sha256_file(root / rel) == R3_PINS[rel]["public"]}
    if only_public and only_public != set(R3_PROJECTION):
        raise RuntimeError("R3: the projected specifications are present in mixed forms")
    if verbose:
        print(f"[E1] amendment log {E1_LOG_REL}: sha256={sha256_file(root / E1_LOG_REL)} (shipped byte for byte)")
    if not only_public:
        copies = e1_reading_copies(root)        # all six reversible E1 transformations, checked first
        if verbose:
            for rel, data in copies.items():
                sha, count = table[rel]
                src_kind = "original" if sha256_file(root / rel) == sha else "reading copy"
                print(f"[E1] {rel}\n       source on disk: {src_kind}; original sha256={sha}; substitutions={count}; "
                      f"reading copy sha256={sha256_bytes(data)}; reversal recovers the original: True")
    shipped, held = export_copies(root)
    if verbose:
        for rel in sorted(R3_PROJECTION):
            kinds = ", ".join(f"line {ln} ({kind})" for ln, _rx, kind in R3_PROJECTION[rel])
            if held[rel] is None:
                print(f"[R3] {rel}\n       source on disk: export copy; public sha256={sha256_bytes(shipped[rel])} equals the pin; "
                      f"masked: {kinds}; the masked bytes are not distributed, so the E1 reversal of this file can be "
                      f"checked only with the pre-registered original (pinned E1 reading copy sha256={R3_PINS[rel]['e1']})")
            else:
                print(f"[R3] {rel}\n       E1 reading copy sha256={R3_PINS[rel]['e1']} (pin, not distributed); export copy "
                      f"sha256={sha256_bytes(shipped[rel])} (pin); masked: {kinds}; putting the held bytes back reproduces "
                      f"the E1 reading copy: True")
        if only_public:
            for rel in sorted(set(table) - set(R3_PROJECTION)):
                sha, count = table[rel]
                print(f"[E1] {rel}\n       source on disk: reading copy; original sha256={sha}; substitutions={count}; "
                      f"reading copy sha256={sha256_bytes(shipped[rel])}; reversal recovers the original: True")
    return shipped


def latex_source_entries() -> list[tuple[Path, str, int]]:
    entries: list[tuple[Path, str, int]] = [
        (PAPER3 / "main.tex", "main.tex", 0o644),
        (PAPER3 / "main.bbl", "main.bbl", 0o644),
        (PAPER3 / "references.bib", "references.bib", 0o644),
        (PAPER3 / "generated" / "pub_macros.tex", "generated/pub_macros.tex", 0o644),
        (PAPER3 / "LICENSE-PAPER", "LICENSE-PAPER", 0o644),
        (PAPER3 / "README.md", "README.md", 0o644),
    ]
    for fig in FIG_PDFS:
        entries.append((PAPER3 / "figures" / fig, f"figures/{fig}", 0o644))
    return entries


def hexagon_source_zip() -> bytes:
    """Only the manuscript and its pdfLaTeX inputs, with fixed ZIP metadata."""
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w") as archive:
        for path, name, mode in sorted(latex_source_entries(), key=lambda entry: entry[1]):
            if name in {"LICENSE-PAPER", "README.md"}:
                continue
            info = zipfile.ZipInfo(name, date_time=(1980, 1, 1, 0, 0, 0))
            info.create_system = 3
            info.external_attr = (0o100000 | mode) << 16
            archive.writestr(info, path.read_bytes(), compress_type=zipfile.ZIP_DEFLATED, compresslevel=9)
    return buffer.getvalue()


def verification_entries(root: Path | None = None) -> list[tuple[Path, str, int]]:
    """Entries of the verification archive, read from the tree rooted at `root` (default: this
    repository; an extracted verification archive has the same layout)."""
    root = ROOT if root is None else root
    paper3 = root / "paper3"
    c_headers = [
        "dd_iv_core.h",
        "qd_core.h",
        "k4_series_qd.h",
        "s20v2_t2d_tm.h",
    ]
    c_cores = [
        "interval_ldlt.c",
        "s20v2_gate20a2a_iv_core.c",
        "s20v2_coons_fem_iv.c",
        "s20a1_qd_core.c",
        "s20v3_smooth_frame_iv.c",
        "s20v4_smooth_frame_iv.c",
    ]
    py_scripts = [
        "s19a_kelvin_exact_weierstrass_cert.py",
        "s19b_kelvin_certified_stability_ldlt.py",
        "s20a1_a15_locked_jet_surrogate.py",
        "s20a1_a15_qd_surrogate.py",
        "s20v2_a1_subthreshold_witness.py",
        "s20v2_a1_exact_expansion_identity.py",
        "s20v2_gate20a2a_certify_surrogate.py",
        "s20v4_diffeo_frame_iv.py",
        "s20v4_gate20a2a_supplement.py",
        "s21_gate20a2b_certify_inverse.py",
        "s21_gate20a2c_certify_contraction.py",
        "s21_gate20b_certify_stability.py",
        "s21_stage0_verify.py",
        "s22_stage1_verify.py",
        "s23_stage2_3_verify.py",
    ]
    structure_certs = [
        "s20v2_a15_rect48_y3reg_surrogate.json",
        "s20v2_a15_rect48_y3reg_ltps.json",
    ]
    result_certs = [
        "S19a_kelvin_weierstrass_cert.json",
        "S19b_kelvin_certified_stability.json",
        "S20a1_locked_jet_surrogate.json",
        "S20a1_qd_surrogate.json",
        "S20v2_A1_subthreshold_witness.json",
        "S20v2_A1_exact_expansion_identity.json",
        "S20v2_gate20a2a_surrogate_certificate.json",
        "S20v4_gate20a2a_supplement_certificate.json",
        "S20v4_gate20a2b_inverse_certificate.json",
        "S20v4_gate20a2c_theorem20a_certificate.json",
        "S20v4_gate20b_theorem20b_certificate.json",
        "S21_gate20a2b_inverse_certificate.json",
        "S21_gate20a2c_theorem20a_certificate.json",
        "S21_gate20b_theorem20b_certificate.json",
        "S21_stage0_certificate.json",
        "S22_stage1_certificate.json",
        "S23_stage2_3_certificate.json",
    ]
    doc_files = [
        "docs/proofs/S21_analytic_S1_S3_S8_and_LM2017_gap.md",
        "docs/proofs/S22_stage1_nonlinear_local_minimality_proof.md",
        "docs/proofs/S23_stage2_3_l1_local_minimality_proof.md",
        "docs/specs/S20v2_certified_curved_a15_twonorm_graded_theorem.md",
        "docs/specs/S20v2_A1_exact_subthreshold_corner_basis_amendment.md",
        E1_LOG_REL,
        R3_SPEC_REL,        # round R3 registration, shipped byte for byte (written after erratum E1)
        "docs/specs/S20v3_certified_curved_a15_hanzawa_quotient_theorem.md",
        "docs/specs/S20v4_certified_curved_a15_diffeo_smooth_collar_theorem.md",
        "docs/specs/S21_stage0_operator_identity_coercivity_and_gmt_gap.md",
        "docs/specs/S22_stage1_nonlinear_local_minimality.md",
        "docs/specs/S23_stage2_3_l1_local_minimality.md",
    ]

    entries: list[tuple[Path, str, int]] = [
        (paper3 / "LICENSE-CODE", "LICENSE-CODE", 0o644),
        (paper3 / "NOTICE", "NOTICE", 0o644),
        (paper3 / "LICENSE-PAPER", "LICENSE-PAPER", 0o644),
        (paper3 / "CITATION.cff", "CITATION.cff", 0o644),
        (paper3 / ".zenodo.json", ".zenodo.json", 0o644),
        (paper3 / "LICENSE-CODE", "paper3/LICENSE-CODE", 0o644),
        (paper3 / "NOTICE", "paper3/NOTICE", 0o644),
        (paper3 / "LICENSE-PAPER", "paper3/LICENSE-PAPER", 0o644),
        (paper3 / "CITATION.cff", "paper3/CITATION.cff", 0o644),
        (paper3 / ".zenodo.json", "paper3/.zenodo.json", 0o644),
        (paper3 / "README.md", "paper3/README.md", 0o644),
        (paper3 / "supplement" / "REPRODUCIBILITY.md", "paper3/supplement/REPRODUCIBILITY.md", 0o644),
        # Amendment A1, rounds R2 and R3: Gate G8 accounting tables (interior paths; ray path) and
        # Gate G9 macro-change lists (documents, the macro values of the superseded generations,
        # generator / checker).
        (paper3 / "supplement" / "A1_R2_INTERIOR_ACCOUNTING.md", "paper3/supplement/A1_R2_INTERIOR_ACCOUNTING.md", 0o644),
        (paper3 / "supplement" / "A1_R3_RAY_ACCOUNTING.md", "paper3/supplement/A1_R3_RAY_ACCOUNTING.md", 0o644),
        (paper3 / "supplement" / "A1_macro_history.json", "paper3/supplement/A1_macro_history.json", 0o644),
        (paper3 / "scripts" / "a1_r2_accounting.py", "paper3/scripts/a1_r2_accounting.py", 0o755),
        (paper3 / "generated" / "pub_macros.tex", "paper3/generated/pub_macros.tex", 0o644),
        (paper3 / "generated" / "ssot_constants.json", "paper3/generated/ssot_constants.json", 0o644),
        (paper3 / "scripts" / "reproduce_all.sh", "paper3/scripts/reproduce_all.sh", 0o755),
        (paper3 / "scripts" / "generate_ssot_macros.py", "paper3/scripts/generate_ssot_macros.py", 0o755),
        (paper3 / "scripts" / "generate_figures.py", "paper3/scripts/generate_figures.py", 0o755),
        (paper3 / "scripts" / "verify_paper3.py", "paper3/scripts/verify_paper3.py", 0o755),
        (paper3 / "scripts" / "build_release_packages.py", "paper3/scripts/build_release_packages.py", 0o755),
        (paper3 / "scripts" / "stamp_doi.py", "paper3/scripts/stamp_doi.py", 0o755),
    ]

    for fn in c_headers + c_cores:
        entries.append((root / "experiments" / "scripts" / fn, f"experiments/scripts/{fn}", 0o644))
    for fn in py_scripts:
        entries.append((root / "experiments" / "scripts" / fn, f"experiments/scripts/{fn}", 0o755))
    for fn in structure_certs:
        entries.append((root / "structures" / "certificates" / fn, f"structures/certificates/{fn}", 0o644))
    for fn in result_certs:
        entries.append((root / "experiments" / "results" / fn, f"experiments/results/{fn}", 0o644))
    for rel in doc_files:
        entries.append((root / rel, rel, 0o644))
    for fig_png in FIG_PNGS:
        entries.append((paper3 / "figures" / fig_png, f"paper3/figures/{fig_png}", 0o644))

    return entries


def smoke_test_archives(latex_tar: Path, verif_tar: Path, pdf_asset: Path | None = None) -> None:
    # 1. Verify zero audit/ or .so paths in both archives
    for archive in (latex_tar, verif_tar):
        with tarfile.open(archive, "r:gz") as tf:
            names = tf.getnames()
            bad = [
                n for n in names
                if "audit/" in n.lower()
                or "prepub_audit" in n.lower()
                or "verifications/" in n.lower()
                or n.endswith((".so", ".pyc", ".pyo", ".dylib", ".o"))
                or "__pycache__" in n
                or "/." in "/" + n and not n.endswith(".zenodo.json")
                or "handoff" in n.lower()
                or "debate" in n.lower()
            ]
            if bad:
                raise RuntimeError(f"Forbidden member(s) inside {archive.name}: {bad}")
            # Gate G9 (literal): no shipped text file states the superseded precision label, except
            # the amendment log, which quotes it twice (in erratum E1 and in the statement of gate G9).
            stale = []
            for member in tf.getmembers():
                if not member.isfile() or not e1_is_text_member(member.name) or member.name == E1_LOG_REL:
                    continue
                n_hits = len(E1_OBSOLETE_LABEL_RE.findall(tf.extractfile(member).read()))
                if n_hits:
                    stale.append((member.name, n_hits))
            if stale:
                raise RuntimeError(f"G9: superseded precision label inside {archive.name}: {stale}")
    print("  [OK] G9 literal scan: no superseded precision label in any shipped text member "
          f"(sole exempted file: {E1_LOG_REL}, which quotes the label in erratum E1 and in gate G9)")

    # 2. Isolated Tectonic compile smoke test on Paper3_LaTeX_Source_v1.0.0.tar.gz, with the fixed
    #    build date of the release pipeline: the PDF compiled from the extracted source archive alone
    #    must equal the released PDF bit for bit.
    tectonic = shutil.which("tectonic") or "/opt/homebrew/bin/tectonic"
    tex_env = os.environ.copy()
    tex_env["SOURCE_DATE_EPOCH"] = RELEASE_SOURCE_DATE_EPOCH
    with tempfile.TemporaryDirectory(prefix="paper3_latex_tar_smoke_") as td:
        tdp = Path(td)
        with tarfile.open(latex_tar, "r:gz") as tf:
            tf.extractall(tdp)
        proc = subprocess.run([tectonic, "main.tex"], cwd=tdp, capture_output=True, text=True, env=tex_env)
        out_pdf = tdp / "main.pdf"
        if proc.returncode != 0 or not out_pdf.exists() or out_pdf.stat().st_size < 100_000:
            raise RuntimeError(
                f"Isolated Tectonic compile FAILED on {latex_tar.name}:\n{proc.stdout}\n{proc.stderr}"
            )
        if pdf_asset is not None and out_pdf.read_bytes() != pdf_asset.read_bytes():
            raise RuntimeError(
                f"The PDF compiled from {latex_tar.name} with SOURCE_DATE_EPOCH={RELEASE_SOURCE_DATE_EPOCH} "
                f"(sha256={sha256_file(out_pdf)}) differs from {pdf_asset.name} (sha256={sha256_file(pdf_asset)})"
            )
        smoke_pdf_sha = sha256_file(out_pdf)
    print(f"  [OK] Isolated Tectonic compile passed on {latex_tar.name} (SOURCE_DATE_EPOCH={RELEASE_SOURCE_DATE_EPOCH}; "
          f"PDF sha256={smoke_pdf_sha}"
          + ("; identical to the released PDF)" if pdf_asset is not None else ")"))

    # 3. Isolated self-containment & SSOT chain smoke test on Paper3_Verification_Certificates_v1.0.0.tar.gz
    with tempfile.TemporaryDirectory(prefix="paper3_verif_tar_smoke_") as td:
        tdp = Path(td)
        with tarfile.open(verif_tar, "r:gz") as tf:
            tf.extractall(tdp)
        # Ensure all 4 required C headers and interval_ldlt.c exist inside extracted bundle
        for req_rel in [
            "NOTICE",
            "paper3/NOTICE",
            "experiments/scripts/dd_iv_core.h",
            "experiments/scripts/qd_core.h",
            "experiments/scripts/k4_series_qd.h",
            "experiments/scripts/s20v2_t2d_tm.h",
            "experiments/scripts/interval_ldlt.c",
            "experiments/scripts/s20v2_gate20a2a_iv_core.c",
            "experiments/scripts/s20v2_coons_fem_iv.c",
            "experiments/scripts/s20v4_smooth_frame_iv.c",
            "structures/certificates/s20v2_a15_rect48_y3reg_surrogate.json",
            "structures/certificates/s20v2_a15_rect48_y3reg_ltps.json",
            "docs/proofs/S21_analytic_S1_S3_S8_and_LM2017_gap.md",
            "docs/proofs/S22_stage1_nonlinear_local_minimality_proof.md",
            "docs/proofs/S23_stage2_3_l1_local_minimality_proof.md",
            "docs/specs/S20v2_certified_curved_a15_twonorm_graded_theorem.md",
            "docs/specs/S20v2_A1_exact_subthreshold_corner_basis_amendment.md",
            E1_LOG_REL,
            R3_SPEC_REL,
            "docs/specs/S20v3_certified_curved_a15_hanzawa_quotient_theorem.md",
            "docs/specs/S20v4_certified_curved_a15_diffeo_smooth_collar_theorem.md",
            "docs/specs/S21_stage0_operator_identity_coercivity_and_gmt_gap.md",
            "docs/specs/S22_stage1_nonlinear_local_minimality.md",
            "docs/specs/S23_stage2_3_l1_local_minimality.md",
            "experiments/scripts/s20v2_a1_subthreshold_witness.py",
            "experiments/results/S20v2_A1_subthreshold_witness.json",
            "experiments/scripts/s20v2_a1_exact_expansion_identity.py",
            "experiments/results/S20v2_A1_exact_expansion_identity.json",
            "experiments/scripts/s23_stage2_3_verify.py",
            "experiments/results/S23_stage2_3_certificate.json",
            "paper3/scripts/reproduce_all.sh",
            "paper3/supplement/REPRODUCIBILITY.md",
            "paper3/supplement/A1_R2_INTERIOR_ACCOUNTING.md",
            "paper3/supplement/A1_R3_RAY_ACCOUNTING.md",
            "paper3/supplement/A1_macro_history.json",
            "paper3/scripts/a1_r2_accounting.py",
            *(f"paper3/figures/{fn}" for fn in FIG_PNGS),
        ]:
            if not (tdp / req_rel).exists():
                raise RuntimeError(f"Missing mandatory archival file in {verif_tar.name}: {req_rel}")

        # Erratum E1 and round R3. The amendment log and the R3 registration are shipped byte for byte.
        # Four specifications are shipped as marked E1 reading copies whose reversal recovers the
        # pre-registered original SHA-256. The two specifications of R3_PROJECTION are shipped as R3
        # export copies (pinned SHA-256): with the originals at hand, putting the held bytes back gives
        # the pinned E1 reading copy, whose reversal recovers the original. Re-packaging the extracted
        # archive (shipped copies as input) reproduces it bit for bit, and modified copies are rejected.
        for rel_same in (E1_LOG_REL, R3_SPEC_REL):
            if (tdp / rel_same).read_bytes() != (ROOT / rel_same).read_bytes():
                raise RuntimeError(f"{rel_same}: the shipped file differs from the source file")
        e1_table = e1_table_from_log((tdp / E1_LOG_REL).read_bytes())
        shipped_copies, shipped_held = export_copies(tdp)
        if any(v is not None for v in shipped_held.values()):
            raise RuntimeError("R3: an extracted projected specification is not the pinned export copy")
        root_copies, root_held = export_copies(ROOT)
        n_e1 = n_r3 = n_r3_local = 0
        for rel, (orig_sha, count) in sorted(e1_table.items()):
            shipped = (tdp / rel).read_bytes()
            header = e1_header(rel, orig_sha, count)
            if shipped != shipped_copies[rel] or shipped != root_copies[rel]:
                raise RuntimeError(f"E1/R3: shipped {rel} is not the copy built from the source tree")
            if rel in R3_PROJECTION:
                pins = R3_PINS[rel]
                r3_head = r3_header(rel, pins["e1"])
                if sha256_bytes(shipped) != pins["public"] or not shipped.startswith(r3_head + header):
                    raise RuntimeError(f"R3: shipped {rel} is not the pinned export copy")
                n_r3 += 1
                if root_held[rel] is None:
                    continue                # no original at hand: the pinned digest is the whole check
                e1_copy = r3_unmask(rel, shipped, root_held[rel])
                if sha256_bytes(e1_copy) != pins["e1"] or not e1_copy.startswith(header):
                    raise RuntimeError(f"R3: putting the held bytes back into {rel} does not give the pinned E1 reading copy")
                n_r3_local += 1
            else:
                if not shipped.startswith(header):
                    raise RuntimeError(f"E1: shipped {rel} is not the marked reading copy")
                e1_copy = shipped
            restored, n_back = E1_REVERSE_RE.subn(E1_OLD_DIGITS, e1_copy[len(header):])
            if n_back != count or sha256_bytes(restored) != orig_sha:
                raise RuntimeError(f"E1: shipped {rel} does not reverse to the original SHA-256")
            if sha256_file(ROOT / rel) == orig_sha and restored != (ROOT / rel).read_bytes():
                raise RuntimeError(f"E1: shipped {rel} does not reverse to the source file")
            n_e1 += 1
        rebuilt = build_deterministic_tar_gz_bytes(verification_entries(tdp), shipped_copies)
        if rebuilt != verif_tar.read_bytes():
            raise RuntimeError("E1/R3: re-packaging the extracted verification archive is not idempotent")
        print(f"  [OK] E1: log shipped unchanged; {n_e1} of {len(e1_table)} reading copies reverse to the original "
              f"SHA-256 ({sum(c for _, c in e1_table.values())} substitutions in the six files)"
              + ("" if n_e1 == len(e1_table) else
                 f"; the other {len(e1_table) - n_e1} are export copies checked against their pinned SHA-256 only "
                 f"(no pre-registered original at hand)"))
        print(f"  [OK] R3: registration shipped unchanged; {n_r3} export copies have the pinned public SHA-256; "
              f"held bytes put back reproduce the pinned E1 reading copy for {n_r3_local} of {n_r3}; "
              f"re-packaging the extracted archive is bit-for-bit idempotent")

        # R3 negative controls: every modified form of an export copy must be rejected as packaging input.
        n_rejected = 0
        for rel in sorted(R3_PROJECTION):
            pub = shipped_copies[rel]
            orig_sha, count = e1_table[rel]
            body_at = pub.index(R3_HEADER_END) + len(R3_HEADER_END) + 2
            sci_at = pub.index(b"\n", body_at + len(e1_header(rel, orig_sha, count))) + 1
            flip = bytes([pub[sci_at] ^ 0x01])
            mutations = {
                "one byte of the text changed": pub[:sci_at] + flip + pub[sci_at + 1:],
                "one byte appended": pub + b"\n",
                "export marker replaced": pub.replace(R3_MASK, b"[masked]"),
                "R3 header removed": pub[body_at:],
                "one byte of the R3 header changed": b"?" + pub[1:],
                "last line removed": pub[:pub.rstrip(b"\n").rindex(b"\n") + 1],
            }
            for what, data in mutations.items():
                if data == pub:
                    raise RuntimeError(f"R3 control: mutation '{what}' of {rel} is void")
                try:
                    r3_export_copy(rel, data, orig_sha, count)
                except RuntimeError:
                    n_rejected += 1
                else:
                    raise RuntimeError(f"R3 control: {rel} with {what} was accepted")
        print(f"  [OK] R3 negative controls: {n_rejected} modified export copies rejected")

        # R3 leak scan: no shipped text member of either archive carries local workspace metadata in a
        # generic form, nor (when the originals are at hand) any of the masked byte strings.
        held_values = sorted({v for vals in root_held.values() if vals for v in vals})
        n_scanned = 0
        for archive in (latex_tar, verif_tar):
            with tarfile.open(archive, "r:gz") as tf:
                for member in tf.getmembers():
                    if not member.isfile():
                        continue
                    data = tf.extractfile(member).read()
                    n_scanned += 1
                    for value in held_values:
                        if value in data:
                            raise RuntimeError(f"R3: a masked span occurs in {archive.name}:{member.name}")
                    if not e1_is_text_member(member.name):
                        continue
                    for rx in R3_LEAK_RES:
                        hit = rx.search(data)
                        if hit:
                            raise RuntimeError(f"R3: local workspace metadata of the form {rx.pattern!r} "
                                               f"in {archive.name}:{member.name}")
        print(f"  [OK] R3 leak scan: {n_scanned} members of both archives; {len(held_values)} held masked byte strings "
              f"and {len(R3_LEAK_RES)} generic patterns of local workspace metadata: no occurrence")

        # Execute generate_ssot_macros.py inside the isolated extracted tarball
        orig_macros = (tdp / "paper3" / "generated" / "pub_macros.tex").read_bytes()
        env = os.environ.copy()
        env["PYTHONDONTWRITEBYTECODE"] = "1"
        proc = subprocess.run(
            [sys.executable, str(tdp / "paper3" / "scripts" / "generate_ssot_macros.py")],
            cwd=tdp,
            capture_output=True,
            text=True,
            env=env,
        )
        if proc.returncode != 0:
            raise RuntimeError(f"Isolated SSOT macro check FAILED on {verif_tar.name}:\n{proc.stderr}")
        regen_macros = (tdp / "paper3" / "generated" / "pub_macros.tex").read_bytes()
        if orig_macros != regen_macros:
            raise RuntimeError("Isolated SSOT macro regeneration differed from archived pub_macros.tex")

        # Amendment A1, round R2 (Gates G8 / G9): inside the extracted archive, the accounting document
        # must equal the one regenerated from the shipped sources, certificates and macro files.
        acc_proc = subprocess.run(
            [sys.executable, str(tdp / "paper3" / "scripts" / "a1_r2_accounting.py")],
            cwd=tdp,
            capture_output=True,
            text=True,
            env=env,
        )
        if acc_proc.returncode != 0:
            raise RuntimeError(
                f"Isolated A1/R2 accounting-document check FAILED on {verif_tar.name}:\n{acc_proc.stdout}\n{acc_proc.stderr}"
            )
        print(f"  {acc_proc.stdout.strip()}  (inside the extracted {verif_tar.name})")

        # Also extract Paper3_LaTeX_Source_v1.0.0.tar.gz into tdp/paper3 and assert verify_paper3.py passes out-of-the-box!
        with tarfile.open(latex_tar, "r:gz") as tf_tex:
            tf_tex.extractall(tdp / "paper3")
        qa_proc = subprocess.run(
            [
                sys.executable,
                str(tdp / "paper3" / "scripts" / "verify_paper3.py"),
                "--render-dir",
                str(tdp / "_smoke_renders"),
            ],
            cwd=tdp,
            capture_output=True,
            text=True,
            env=env,
        )
        if qa_proc.returncode != 0:
            raise RuntimeError(
                f"Combined two-tarball verify_paper3.py check FAILED:\n{qa_proc.stdout}\n{qa_proc.stderr}"
            )
    print(f"  [OK] Isolated archive completeness, SSOT chain & combined verify_paper3.py check passed on {verif_tar.name}")


def format_size(num_bytes: int) -> str:
    if num_bytes >= 1024 * 1024:
        return f"{num_bytes / (1024 * 1024):.2f} MiB ({num_bytes:,} bytes)"
    return f"{num_bytes / 1024:.2f} KiB ({num_bytes:,} bytes)"


def main() -> int:
    ap = argparse.ArgumentParser(description="Build deterministic Zenodo v1.0.0 release packages for Paper 3.")
    ap.add_argument("--skip-verify", action="store_true", help="Skip re-running verify_paper3.py")
    ap.add_argument("--check-e1", action="store_true",
                    help="Only build and check the six E1 reading copies and the two R3 export copies "
                         "(no file is written)")
    args = ap.parse_args()

    if args.check_e1:
        e1_check()
        print("[OK] E1 reading-copy and R3 export-copy checks passed")
        return 0

    env = os.environ.copy()
    env["PYTHONDONTWRITEBYTECODE"] = "1"

    if not args.skip_verify:
        with tempfile.TemporaryDirectory(prefix="paper3_pdf_qa_") as qa_td:
            subprocess.run(
                [
                    sys.executable,
                    str(PAPER3 / "scripts" / "verify_paper3.py"),
                    "--render-dir",
                    str(Path(qa_td) / "renders"),
                ],
                check=True,
                env=env,
            )

    RELEASE.mkdir(parents=True, exist_ok=True)

    # 1. Standalone PDF
    pdf_dst = RELEASE / PDF_ASSET_NAME
    shutil.copyfile(PAPER3 / "main.pdf", pdf_dst)

    # 2. Deterministic LaTeX source tarball (build twice to assert bit-for-bit determinism)
    latex_entries = latex_source_entries()
    latex_bytes_1 = build_deterministic_tar_gz_bytes(latex_entries)
    latex_bytes_2 = build_deterministic_tar_gz_bytes(latex_entries)
    if sha256_bytes(latex_bytes_1) != sha256_bytes(latex_bytes_2):
        raise RuntimeError("Non-deterministic tarball build detected for LaTeX source package")
    latex_dst = RELEASE / LATEX_TAR_NAME
    latex_dst.write_bytes(latex_bytes_1)

    # 3. Deterministic Verification Certificates tarball (build twice to assert bit-for-bit determinism)
    verif_entries = verification_entries()
    verif_bytes_1 = build_deterministic_tar_gz_bytes(verif_entries, e1_check())
    verif_bytes_2 = build_deterministic_tar_gz_bytes(verif_entries, export_copies()[0])
    if sha256_bytes(verif_bytes_1) != sha256_bytes(verif_bytes_2):
        raise RuntimeError("Non-deterministic tarball build detected for Verification Certificates package")
    verif_dst = RELEASE / VERIF_TAR_NAME
    verif_dst.write_bytes(verif_bytes_1)

    # 4. Smoke-test both archives in isolated temporary directories
    smoke_test_archives(latex_dst, verif_dst, pdf_dst)

    # 5. Emit SHA256SUMS.md
    assets = [pdf_dst, latex_dst, verif_dst]
    lines = [
        "# Project Kelvin — Paper 3 (`v1.0.0`) Release Asset Checksums (SHA-256)",
        "",
        "All tarballs are built deterministically (`mtime = 0`, `uid = gid = 0`, sorted POSIX USTAR entries, `gzip mtime = 0`).",
        f"The PDF is compiled by Tectonic with the fixed build date `SOURCE_DATE_EPOCH={RELEASE_SOURCE_DATE_EPOCH}`; "
        "compiling the extracted LaTeX source archive with the same value reproduces it bit for bit.",
        "Internal pre-publication review logs are excluded from the archives.",
        "",
        "| Asset Filename | License | Size | SHA-256 Digest |",
        "| :--- | :---: | :---: | :--- |",
    ]
    licenses_map = {
        PDF_ASSET_NAME: "`CC-BY-4.0`",
        LATEX_TAR_NAME: "`CC-BY-4.0`",
        VERIF_TAR_NAME: "`Apache-2.0` / `CC-BY-4.0`",
    }
    print("\n=== BUILT PAPER 3 ZENODO v1.0.0 RELEASE ASSETS ===")
    for p in assets:
        digest = sha256_file(p)
        sz = p.stat().st_size
        print(f"  {p.name:50s}  {format_size(sz):>28s}  sha256={digest}")
        lines.append(f"| `{p.name}` | {licenses_map[p.name]} | {format_size(sz)} | `{digest}` |")

    lines.extend([
        "",
        "## Standard `sha256sum -c` Block",
        "",
        "```text",
    ])
    for p in assets:
        lines.append(f"{sha256_file(p)}  {p.name}")
    lines.extend([
        "```",
        "",
    ])

    sha_path = RELEASE / SHA_MANIFEST_NAME
    sha_path.write_text("\n".join(lines), encoding="utf-8")
    print(f"[OK] Wrote {sha_path}")
    source_zip = hexagon_source_zip()
    if source_zip != hexagon_source_zip():
        raise RuntimeError("Non-deterministic Hexagon ZIP")
    zip_path = RELEASE / "hexagon" / "Paper3_Hexagon_pdfLaTeX_Source_v1.0.0.zip"
    zip_path.parent.mkdir(exist_ok=True)
    zip_path.write_bytes(source_zip)
    print(f"[OK] Wrote {zip_path.name} sha256={sha256_bytes(source_zip)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
