# Final Submission Check (T32 Phase 3) and Package Manifest

Manuscript of record: `manuscript/main.tex` → `manuscript/main.pdf` (13 pages),
CI-built on every push. Checks were originally run against commit `001d2b5` and
re-verified after each later pass; the only manuscript changes ever made are the
title-page `\author` block, the approved companion-paper citation (`\bibitem` +
first-use `\cite`), and the sentence-case title — **no proof, theorem, result, or scope
changes**. **Journal selected under the author's non-Q1 rule: Advances in Mathematics of
Communications (Q2 verified); neutral backup files retained.**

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

**Approved decisions applied this pass (see `AUTHOR_FINAL_DECISION_SHEET.md`):**

4. ✅ **Public repository URL** — verified public and used in the data-availability
   statement: `https://github.com/arunyadav0307-stack/Dihedral-Quantum-Codes`.
   **Zenodo DOI: NOT REQUIRED — DO NOT CREATE** (author decision, GitHub-only policy).
5. ✅ **Companion citation APPROVED and implemented** — Willenborg–Borello–Horlemann–
   Islam, *Dihedral quantum codes*, J. Algebra Appl. 24 (2025), no. 13–14, 2541028,
   DOI 10.1142/S0219498825410282; arXiv:2310.15092 — added as `\bibitem{WillBorHorIsl25}`
   and cited at first use (bibliography now 22 items, all cited).
6. ✅ **E-mail PROVIDED** — `arunyadav0307@gmail.com` (cover letters, author block).
7. ✅ **CRediT APPROVED** — exact statement inserted in both cover letters.
8. ✅ **Journal selection** — non-Q1 rule applied; **selected: Advances in Mathematics
   of Communications** (Q2, SCImago/Scopus 2025; IF 0.8 official); FFA excluded (Q1);
   DCC quartile uncertain; QIP backup (Q2). See `JOURNAL_SPECIFIC_AIMS.md`.
9. ⚠️ **ORCID — DUMMY PLACEHOLDER** —
   `0000-0000-0000-0000 (DUMMY PLACEHOLDER — REPLACE BEFORE SUBMISSION)`; flagged in
   `REMAINING_AUTHOR_INPUT.md` and `ABSTRACT_KEYWORDS.md`. **Must be replaced (or
   omitted) before submission — never presented as real.**
10. ⬜ **Author submission actions** — create the AIMS EditFlow account and upload
    (deliberately not performed by the package); optional language editing.

## E. Package contents

- `submission/AUTHOR_FINAL_DECISION_SHEET.md` — approved decisions register (email,
  CRediT, companion citation, non-Q1 journal selection, ORCID dummy, GitHub-only).
- `submission/REMAINING_AUTHOR_INPUT.md` — what is left (dummy ORCID + author actions).
- `submission/JOURNAL_SHORTLIST.md` — 5 verified journals + selection outcome table.
- `submission/JOURNAL_SPECIFIC_AIMS.md` — AIMS requirements record and quartile
  verification.
- `submission/COVER_LETTER_AIMS.md` — addressed cover letter + approved declarations.
- `submission/COVER_LETTER.md` — journal-neutral backup (updated with approved
  decisions).
- `submission/ABSTRACT_KEYWORDS.md` — title, author block (e-mail + flagged ORCID),
  abstract, keywords, contributions, MSC.
- `submission/SUBMISSION_CHECKLIST.md` — this file.
- Manuscript: `manuscript/main.tex` → `manuscript/main.pdf` (approved citation +
  sentence-case title + author block; mathematics unchanged).

## F. Final status

- **NON-Q1 JOURNAL PACKAGE READY — ORCID PLACEHOLDER REMAINS.** The recommended
  non-Q1 journal (Advances in Mathematics of Communications, Q2 verified) has a prepared
  cover letter and requirements record; all approved decisions are implemented
  consistently across the package and the manuscript; the source/PDF are CI-green.
- **Not yet submission-ready** because of the flagged dummy ORCID
  (`0000-0000-0000-0000 … REPLACE BEFORE SUBMISSION`) and the author-side actions
  (EditFlow account/upload; optional language editing). No other author input is
  missing.
- No mathematical, structural, or bibliographic blockers remain (T31 decision A; claim-
  scope checks above still pass; this pass changed no proofs, results, or scope).
