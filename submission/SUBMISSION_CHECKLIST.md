# Final Submission Check (T32 Phase 3) and Package Manifest

Manuscript of record: `manuscript/main.tex` → `manuscript/main.pdf` (13 pages),
CI-built on every push. Checks below were originally run against commit `001d2b5` and
re-verified after the author-metadata finalization pass (which added only the title-page
`\author` block and updated `submission/` documents — no proof, theorem, or scope
changes). **Journal not selected; package is journal-neutral.**

## A. Claim-scope checks (no proof text was modified in T32 or the finalization pass)

| Check | Result |
|---|---|
| Title matches proved scope | ✅ Title says "…and the Status of the Distance Bound" — status, not a blanket proof claim. |
| m=1 bound not presented as general-m | ✅ Abstract item (iii) states the bound is proved "at m_A = m_B = 1 under … ≤ 2"; Theorem 6.6 carries exactly those hypotheses; `rem:ell2` marks (ell2) load-bearing. |
| Conditional general result described accurately | ✅ Abstract item (iv) and Theorem 6.8 state the bound follows from the single explicit hypothesis (G2); `rem:status` and `tab:status` record (G2) as open in general and proved only at m=1 under (ell2). |
| No theorem claimed beyond established scope | ✅ `tab:status` lists every claim as Proved / Conditional / Open / Disproved; conclusion repeats the same split; abstract states the general bound is "neither proved nor disproved". |
| Original final step honestly characterized | ✅ Rowspace zero-extension marked *disproved* with explicit counterexamples (union ranks 9>8 at D₈, 15 vs 27 at D₁₆); only the theorem-specific (G2) is left open. |
| References consistent | ✅ 21 bibliography items, all 21 cited, none missing/fabricated (comm check: 0 uncited, 0 dangling); 0 undefined `\ref`/`\eqref` in `main.log`. |
| Abstract matches manuscript content | ✅ Abstract reproduced verbatim in `ABSTRACT_KEYWORDS.md`; ≈233 words. |
| Keywords/classification present | ✅ 7 keywords + suggested MSC 2020 codes (94B60, 94B05, 20C30, 16S34, 81P70). |

## B. Build and file integrity

| Check | Result |
|---|---|
| PDF readable and complete | ✅ 13 pages, 348,713 bytes; CI log: 0 lines starting `!`, 0 undefined references/citations. |
| PDF ↔ source same version | ✅ `main.log` "Output written on main.pdf" matches the committed PDF byte size; source and PDF are pushed together on every run. |
| CI status | ✅ Push-triggered pdflatex ×2 with error gate; green on all runs of this branch (49999866218, 50000907881, and the finalization runs recorded in `gh run list`). |
| No duplicate manuscript copies created | ✅ Manuscript kept in `manuscript/`; submission documents only under `submission/`. |
| Existing artifacts untouched | ✅ Finalization changed only `submission/` documents plus the one-line title-page `\author` metadata in `manuscript/main.tex`. |

## C. LaTeX readiness for journal-template conversion

- Standard `article` class, `amsmath/amssymb/amsthm`, `booktabs`, `hyperref`;
  numbered theorem/lemma/proposition/definition/remark environments with stable labels —
  straightforward to port to whichever journal class is chosen later.
- Conversion notes (apply only after a journal is selected): (1) remove `\date{\today}`
  if the journal forbids a date; (2) bibliography is a manual `thebibliography`
  (21 items) — optional conversion to BibTeX; (3) any journal-specific abstract length,
  keyword-count, index-term, or file-format requirements are applied at that point —
  nothing journal-specific has been pre-applied.
- No proof text was rewritten in T32 or the finalization pass.

## D. Author-confirmation items

**Provided and incorporated (finalization pass):**

1. ✅ **Author name and affiliation** — Arun Kumar Yadav, School of Basic and Applied
   Sciences, K.R. Mangalam University, Gurugram, Haryana, India — added to the cover
   letter signature, `ABSTRACT_KEYWORDS.md`, and the manuscript title page (`\author`).
2. ✅ **Funding declaration** — "This research received no external funding."
3. ✅ **Conflict-of-interest declaration** — "The author declares no conflict of interest."

**Resolved at readiness check:**

4. ✅ **Public repository URL** — verified **public** via the GitHub API and filled into
   the data-availability statement: `https://github.com/arunyadav0307-stack/Dihedral-Quantum-Codes`
   (archival DOI remains optional).
5. ✅ **"Accompanying manuscript" identified** — Willenborg–Borello–Horlemann–Islam,
   *Dihedral quantum codes*, J. Algebra Appl. 24 (2025), no. 13–14, 2541028,
   DOI 10.1142/S0219498825410282 (arXiv:2310.15092), verified from the project source
   PDF and the publisher page; ready-to-use bibliography entry prepared. Source text
   left untouched pending the author's confirmation to cite.

**Still open — consolidated with drafts in `AUTHOR_FINAL_DECISION_SHEET.md`
(plain list in `REMAINING_AUTHOR_INPUT.md`; nothing invented, nothing approved yet):**

6. ⬜ **E-mail address** — required before submission (hard requirement).
7. ⬜ **ORCID** — only if the chosen journal demands it.
8. ⬜ **Author contribution (CRediT) statement** — proposed sole-author draft on the
   decision sheet (Decision 2) awaiting author confirmation.
9. ⬜ **Companion-citation confirmation** — identified citation + ready LaTeX/BibTeX
   entries on the decision sheet (Decision 3) awaiting approval.
10. ⬜ **Journal selection** — pending (Decision 4; neutral comparison table on the
    decision sheet, full facts in `JOURNAL_SHORTLIST.md`).

## E. Package contents

- `submission/JOURNAL_SHORTLIST.md` — 5 verified journals; comparison only, **no
  journal selected**.
- `submission/ABSTRACT_KEYWORDS.md` — title, author block, abstract, keywords,
  contributions, MSC.
- `submission/COVER_LETTER.md` — general cover letter + declarations (funding and COI
  finalized; repository URL filled; companion citation identified; placeholders only for
  e-mail and CRediT).
- `submission/AUTHOR_FINAL_DECISION_SHEET.md` — all outstanding decisions in one place,
  with proposed drafts (CRediT, companion citation) and a neutral journal comparison.
- `submission/REMAINING_AUTHOR_INPUT.md` — plain list of the missing inputs.
- `submission/SUBMISSION_CHECKLIST.md` — this file.
- Manuscript: `manuscript/main.tex`, `manuscript/main.pdf` (title-page author metadata
  only; mathematics unchanged).

## F. Final status

- **AUTHOR DECISIONS READY FOR CONFIRMATION.** The generic package is complete,
  journal-neutral, internally consistent, and now consolidates every outstanding choice
  in `AUTHOR_FINAL_DECISION_SHEET.md` (with proposed drafts clearly marked as not yet
  approved). Actual submission still waits on the author's confirmations — at minimum
  the e-mail (hard requirement), the CRediT confirmation, the companion-citation
  approval (plus its one-line bibliography edit), and a journal selection.
- No mathematical, structural, or bibliographic blockers remain (T31 decision A; T32
  Phase 3 checks all pass; finalization and readiness checks changed no results).
