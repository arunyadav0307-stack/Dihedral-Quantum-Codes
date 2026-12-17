# Final Submission Check (T32 Phase 3) and Package Manifest

Manuscript of record: `manuscript/main.tex` (982 lines) → `manuscript/main.pdf`
(13 pages), commit `001d2b5`, CI-built (run 50000907881, success). Checks below were run
against that exact version.

## A. Claim-scope checks (no proof text was modified in T32)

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
| PDF ↔ source same version | ✅ `main.log` "Output written on main.pdf (13 pages, 348713 bytes)" matches committed PDF byte size; both from commit `001d2b5`. |
| CI status | ✅ Runs 49999866218 and 50000907881: success (push-triggered pdflatex ×2 with error gate). |
| No duplicate manuscript copies created | ✅ Manuscript kept in `manuscript/`; only the four submission documents added under `submission/`. |
| Existing artifacts untouched | ✅ T32 modified no research files; only new files under `submission/`. |

## C. LaTeX readiness for journal-template conversion

- Standard `article` class, `amsmath/amssymb/amsthm`, `booktabs`, `hyperref`;
  numbered theorem/lemma/proposition/definition/remark environments with stable labels —
  straightforward to port to any journal class (Springer `svjour3`/`sn-jnl`, AIMS
  template, IEEE `IEEEtran`).
- Conversion notes: (1) remove `\date{\today}` if the journal forbids a date;
  (2) bibliography is a manual `thebibliography` (21 items) — optional conversion to
  BibTeX; (3) for IEEE: restyle the abstract to one paragraph without abbreviations
  (≤250 words), add 5–10 index terms, and produce a single-column review copy;
  (4) for Springer (DCC/QIP): the submission form requires 4–6 keywords (we have 7 —
  trim to 6 if needed), MSC codes, and a data-availability statement (all provided).
- No proof text was rewritten in T32.

## D. Author-confirmation items (must be completed before actual submission)

1. **Author list, affiliations, corresponding e-mail, ORCID** — absent from the
   manuscript source (no `\author` field) and repository README; required by every
   target journal (IEEE requires ORCID for all authors).
2. **Author contribution statement** — draft/template provided in `COVER_LETTER.md`;
   must be filled in CRediT form.
3. **Competing-interests declaration** — draft provided; confirm wording.
4. **Funding statement** — no funding data exists anywhere; choose the unfunded or
   funded wording in `COVER_LETTER.md`.
5. **Public repository URL / archival DOI** for the data-and-code statement — confirm
   the GitHub repository will be publicly accessible (and consider Zenodo archiving).
6. **"Accompanying manuscript" citation** — the paper refers throughout to an
   accompanying manuscript not in the bibliography; supply its citation/preprint ID or a
   supplementary copy for the referees.
7. **Journal choice sign-off** — first choice AMC (`JOURNAL_SHORTLIST.md`); confirm
   target before formatting the final template pass.

## E. Package contents

- `submission/JOURNAL_SHORTLIST.md` — 5 verified journals + recommendation.
- `submission/ABSTRACT_KEYWORDS.md` — title, abstract, keywords, contributions, MSC.
- `submission/COVER_LETTER.md` — cover letter + declarations (with placeholders).
- `submission/SUBMISSION_CHECKLIST.md` — this file.
- Manuscript (unchanged): `manuscript/main.tex`, `manuscript/main.pdf`.

## F. Final status

- **Decision: ready for journal-specific formatting and submission once the seven
  author-confirmation items in section D are supplied.**
- No mathematical, structural, or bibliographic blockers remain (T31 decision A;
  T32 Phase 3 checks all pass).
