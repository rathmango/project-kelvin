# Project Kelvin (Paper 2) — Official Publication & Registration Playbook (`v1.0.0`)

**Author:** Mingyu Jeong ([ORCID: 0009-0004-7781-2004](https://orcid.org/0009-0004-7781-2004)) · **GitHub:** `rathmango/project-kelvin` · **License:** `Apache-2.0`

This checklist cleanly separates **locally completed & verified artifacts** (on branch `paper2-release`) from the **manual external authentication / click-to-publish actions** requiring Mingyu Jeong.

---

## 1. GitHub Public Branch & Frozen Release (`v2.0.0-paper2`)

### Completed Locally
- Isolated Lean 4 (`v4.36.0`) selected project under `formalization_a15/` (`Challenge.lean` = 291 lines / 27.3 kB, zero external imports, 7 compared theorems) — **locally verified via Stage A (`docs/verifications/palomar_a15_mechanical.json`, all six checkers passing with `dirty: false`) and audited via independent 7-pass local Stage B pre-flight (`docs/verifications/palomar_a15_review.json`; confirm `gate_pass: true` and `outcome: neutral` in that pinned review artifact prior to official Palomar submission)**.
- Pure-`A15` Paper 2 manuscript (`paper2/main.tex`, `paper2/main.pdf`, `paper2/main.bbl`, `paper2/references.bib`, `paper2/figures/fig1..3.{pdf,png}`) — **19 pages, compiled with Tectonic, visually verified, `verify_paper2.py` 0 errors, independently audited in `paper2/audit/PAPER2_FACTUAL_AUDIT.md`**.
- Companion Group 4 archival technical note (`paper2_note/main.pdf`, 7 pages, Zenodo only) + revised Paper 1 `v1.1.0` (`paper/main.pdf`, 23 pages), with all release archives built and checksum-verified under `paper/release/`, `paper2/release/`, and `paper2_note/release/`.

### Manual Steps (Mingyu Jeong)
1. Push branch `paper2-release` (and/or merge into `main`) on `https://github.com/rathmango/project-kelvin` and record the exact immutable 40-char commit SHA.
2. Create GitHub Release tag `v2.0.0-paper2` attaching `paper2/main.pdf`, `paper2/release/zenodo_paper2_package.zip`, and `paper2/release/arxiv_submission.tar.gz`.
3. Separately update Paper 1 on Zenodo (`10.5281/zenodo.24756008` → New Version `v1.1.0` using `paper/main.pdf` + `paper/release/zenodo_paper1_package.zip`) and **withdraw** Paper 1's earlier Palomar submission (`9b04380`).

---

## 2. Zenodo Pre-Reserved DOIs (Paper 2 + Companion Group 4 Note)

### A. Paper 2 (`paper2/release/zenodo_paper2_package.zip`)
1. Sign in with ORCID/GitHub at <https://zenodo.org/uploads/new>.
2. Click **"No"** under DOI → **"Reserve DOI"** (`10.5281/zenodo.YYYYYYY`). *(Do NOT click Publish yet!)*
3. Run locally:
   ```bash
   python3 paper2/scripts/stamp_doi.py --doi 10.5281/zenodo.YYYYYYY
   ```
   This stamps the exact DOI into `paper2/main.tex`, `paper2/CITATION.cff`, `formalization_a15/formalization.yaml`, `paper2/release/ARXIV_METADATA.txt`, `paper2/release/HEXAGON_METADATA.md`, `paper2/release/JOURNAL_SUBMISSION_GUIDE.md`, and `paper2/release/ORCID_WORKS_RECORD.bib`, recompiles `paper2/main.pdf`, and rebuilds all 5 Paper 2 release archives.
4. Upload `paper2/main.pdf` and `paper2/release/zenodo_paper2_package.zip`, copy metadata from `paper2/.zenodo.json` (linking `continues: 10.5281/zenodo.24756007`), verify ORCID `0009-0004-7781-2004`, and click **Publish**.

### B. Companion Group 4 Technical Note (`paper2_note/release/zenodo_group4_note_package.zip` — Zenodo Only)
1. Create a second Zenodo upload (`Upload type: Publication → Technical note`) using `paper2_note/main.pdf`, `paper2_note/release/zenodo_group4_note_package.zip`, and `paper2_note/.zenodo.json` (linking `isSupplementTo` Paper 2 DOI and Paper 1 concept DOI `10.5281/zenodo.24756007`).

---

## 3. Palomar Registry Submission (`formalization_a15/` ONLY)

> **Honest Pre-Flight Status:** `formalization_a15/` passed **local** `palomar-preflight` Stage A (`docs/verifications/palomar_a15_mechanical.json`, 6 checkers via `lake comparator --paranoid`, `dirty: false`) against pinned `PalomarPolicy` (`4edd8c6c`). Check the accompanying independent 7-pass local Stage B review record (`docs/verifications/palomar_a15_review.json` and `docs/verifications/palomar_a15_review_summary.md`) at the final pinned commit before submitting. Local pre-flight compliance does **not** guarantee official acceptance and is **not** an issued Palomar Registry ID until officially registered.

### Manual Steps (Mingyu Jeong)
1. After pushing the final commit (with Paper 2 DOI stamped if desired) to `https://github.com/rathmango/project-kelvin`, submit the immutable 40-char commit SHA at <https://submit.palomar-registry.org/> with:
   - **Repository:** `rathmango/project-kelvin`
   - **Comparator configuration path:** `formalization_a15/comparator.json`
   - **Project path / subdirectory:** `formalization_a15` (if requested; `formalization_a15/formalization.yaml` is co-located)
   - **Existing Palomar ID:** *(leave blank)*
   - **Authorization:** `"I am a responsible author or maintainer"`
2. Wait for official mechanical verification + editorial review; if accepted, stamp the issued `PALOMAR-2026-...` ID via `paper2/scripts/stamp_doi.py --doi 10.5281/zenodo.YYYYYYY --palomar PALOMAR-2026-...`.

---

## 4. Hexagon (`hexagonmath.org`) Submission (Paper 2)

- Upload `paper2/release/hexagon_submission.zip` (LaTeX + 3 PDF figures ONLY — **ZERO Lean/Python/C code**).
- Optionally attach `paper2/release/HEXAGON_AI_DISCLOSURE.md`.
- Paste metadata, license (`CC BY 4.0`), and AI disclosure from `paper2/release/HEXAGON_METADATA.md`.

---

## 5. arXiv & Journal Submission (Paper 2)

- **arXiv (`math.MG`; cross-list `math.CO`, `math.OC`, `cs.LO`):** Upload `paper2/release/arxiv_submission.tar.gz` and paste metadata + `<1,920`-char abstract from `paper2/release/ARXIV_METADATA.txt`. *(Note: arXiv caps 2 submissions/calendar month; plan Paper 1 `v1.1.0` + Paper 2 `v1.0.0` accordingly.)*
- **Journal:** Use `paper2/release/journal_submission.zip` + cover letter in `paper2/release/JOURNAL_SUBMISSION_GUIDE.md`.

---

## 6. ORCID Works Linking (Post-DOI)

Once Zenodo DOIs are published, authorize **DataCite Auto-Update** on <https://orcid.org/my-orcid> or import `paper2/release/ORCID_WORKS_RECORD.bib` via **Works → Add → Add BibTeX**.
