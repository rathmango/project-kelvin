# Project Kelvin (Paper 1) — Official Publication & Registration Playbook (`v1.1.0` Revised Release)

**Author:** Mingyu Jeong ([ORCID: 0009-0004-7781-2004](https://orcid.org/0009-0004-7781-2004)) · **GitHub:** `rathmango/project-kelvin` · **License:** `Apache-2.0`

This checklist cleanly separates **locally completed & verified artifacts** from the **manual external authentication / click-to-publish actions** requiring Mingyu Jeong.

---

## 1. GitHub Public Repository & Frozen Paper 1 Release (`v1.1.0-paper1`)

### Completed Locally
- Root `LICENSE` (`Apache-2.0`), `CITATION.cff`, `.zenodo.json`, publication-grade `README.md`.
- Palomar-compatible root Lean 4 (`v4.36.0`) package (`Challenge.lean`, `Solution.lean`, `KelvinFoam.lean`, `KelvinFoam/{Z13Unique,Z13Halo}.lean`, `comparator.json`, `formalization.yaml`, `lakefile.toml`, `lake-manifest.json`, `lean-toolchain`, `.github/workflows/palomar-preflight.yml`) — **locally verified across six checkers in total (`lake comparator --paranoid`)**.
- Paper 1 manuscript (`paper/main.tex`, `paper/main.pdf`, `paper/main.bbl`, `paper/references.bib`, `paper/figures/fig1..4.{pdf,png}`) — **compiled with Tectonic & visually inspected page-by-page, 0 errors**.

### Manual Steps (Mingyu Jeong)
1. Create the public GitHub repository `https://github.com/rathmango/project-kelvin` (or run `gh repo create rathmango/project-kelvin --public --source=. --remote=origin`).
2. Push the clean frozen Paper 1 commit/branch to `main` (Note: to keep Paper 1 strictly frozen to Cycle 3A without Cycle 3B clutter on the `v1.0.0-paper1` release tag, create a clean branch/tag `v1.1.0-paper1` or release directly from the verified Paper 1 commit and attach `paper/main.pdf` + `paper/release/zenodo_paper1_package.zip` + `paper/release/arxiv_submission.tar.gz`).

---

## 2. Zenodo Pre-Reserved DOI & Permanent Archival Registration

### Recommended Workflow (Pre-Reserve DOI -> Stamp into Final PDF -> Publish)
1. Sign in with ORCID/GitHub at <https://zenodo.org/uploads/new>.
2. In the **DOI** section, click **"No"** ("Do you already have a DOI?") -> click **"Reserve DOI"** to obtain your exact reserved DOI (`10.5281/zenodo.XXXXXXX`). *(Do NOT click Publish yet!)*
3. Run the automated stamping & rebuild command locally:
   ```bash
   .venv/bin/python paper/scripts/stamp_doi.py --doi 10.5281/zenodo.XXXXXXX
   ```
   This automatically stamps the exact DOI into `paper/main.tex`, `CITATION.cff`, `formalization.yaml`, `paper/release/ARXIV_METADATA.txt`, `paper/release/HEXAGON_METADATA.md`, and `paper/release/ORCID_WORKS_RECORD.bib`, recompiles `paper/main.pdf` via Tectonic, and rebuilds ALL submission bundles (`hexagon_submission.zip`, `arxiv_submission.tar.gz`, `overleaf_project.zip`, `journal_submission.zip`, `zenodo_paper1_package.zip`).
4. Upload `paper/main.pdf` and `paper/release/zenodo_paper1_package.zip` to the Zenodo draft, copy metadata from `.zenodo.json`, verify author ORCID `0009-0004-7781-2004`, and click **Publish**.
5. *(Alternative automatic GitHub–Zenodo webhook)*: Enable `rathmango/project-kelvin` at <https://zenodo.org/account/settings/github/> BEFORE publishing the GitHub Release `v1.1.0-paper1`; Zenodo automatically ingests `.zenodo.json` + `CITATION.cff` and mints Concept + Version DOIs within 1–2 minutes.

---

## 3. Palomar Registry Status (Withdraw Paper 1 `9b04380`; Submit Paper 2 `formalization_a15/`)

> **Governance Decision (`paper2/audit/PUBLICATION_STRATEGY_DEBATE.md`, Architecture E):**
> Paper 1's core contributions are computational-geometric (exact-$\mathbb{Q}$ periodic PL certification + `s10_N12_f13_0_stressfree` + Laguerre campaign), which lie outside Lean 4; the official Palomar submission (`9b04380`) passed all six mechanical checkers but was declined editorially on notability/bridging grounds.
> - **Action for Paper 1:** **Withdraw** the pending Paper 1 Palomar submission (`9b04380`) at <https://submit.palomar-registry.org/>. Keep Paper 1's remediated `v1.1.0` Lean package as an honest, locally 6-checker-verified companion artifact on GitHub and Zenodo (new version `v1.1.0` under concept DOI `10.5281/zenodo.24756007`, preserving `v1.0.0` version DOI `10.5281/zenodo.24756008`), and submit the revised `v1.1.0` manuscript to **Zenodo**, **Hexagon**, and **arXiv**.
> - **Dedicated Palomar Candidate:** Submit **Paper 2's isolated Lean 4 selected project** (`formalization_a15/`, see `paper2/release/PUBLICATION_CHECKLIST.md`) instead!

---

## 4. Hexagon (`hexagonmath.org`) Submission

### Ready Artifacts
- Source archive (LaTeX + figures ONLY, ZERO Lean/Python code per Hexagon rules): `paper/release/hexagon_submission.zip`
- Copy-paste metadata & AI disclosure: `paper/release/HEXAGON_METADATA.md`
- Optional AI provenance supplementary file: `paper/release/HEXAGON_AI_DISCLOSURE.md`

### Manual Steps (Mingyu Jeong)
1. Sign in via ORCID (`0009-0004-7781-2004`) at <https://hexagonmath.org/>.
2. Click **Submit**, upload `paper/release/hexagon_submission.zip` (and optionally attach `HEXAGON_AI_DISCLOSURE.md`).
3. Paste Title, Sole Contributor (Mingyu Jeong), Classification, License (`CC BY 4.0`), Abstract, Palomar/GitHub/Zenodo links, and AI disclosure from `paper/release/HEXAGON_METADATA.md`, inspect the compiled preview, and submit (1 deposit/day limit for new accounts; ~48h moderation).

---

## 5. arXiv & Journal Submission

### arXiv (`math.MG`; cross-list `math.CO`, `math.OC`, `cs.LO`)
1. Verify/re-inspect `paper/main.pdf` (already compiled & visually verified locally; `paper/release/overleaf_project.zip` also available).
2. Upload `paper/release/arxiv_submission.tar.gz` at <https://arxiv.org/submit>.
3. Paste metadata & `<1,920`-char abstract from `paper/release/ARXIV_METADATA.txt`, verify rendered preview PDF, and submit. *(Note: arXiv caps accounts at 2 submissions per calendar month / 3 active; if `math.MG` endorsement is not yet granted from Project 103, obtain endorsement first.)*

### Journal Submission
- Use `paper/release/journal_submission.zip` and the cover letter & target journal list in `paper/release/JOURNAL_SUBMISSION_GUIDE.md` (ideally after sending `paper/gabbrielli_inquiry_draft.md` to Dr. Gabbrielli).

---

## 6. ORCID Works Linking (Post-DOI)

Once the Zenodo DOI (`10.5281/zenodo.XXXXXXX`) is published:
1. **Automatic (Recommended — DataCite Auto-Update):** Sign in to <https://orcid.org/my-orcid> → **Works → Add → Search & link → DataCite** → authorize DataCite to auto-link all Zenodo records carrying ORCID `0009-0004-7781-2004`.
2. **Direct DOI Import (Instant):** On <https://orcid.org/my-orcid> → **Works → Add → Add DOI** → enter `10.5281/zenodo.XXXXXXX` → click **Retrieve work details** → Save.
3. **BibTeX Fallback:** Import `paper/release/ORCID_WORKS_RECORD.bib` (updated automatically by `stamp_doi.py`) via **Works → Add → Add BibTeX**.
