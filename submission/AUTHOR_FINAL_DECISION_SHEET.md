# Author Final Decision Sheet

**Purpose:** consolidate every outstanding decision into one place for the sole author.
Nothing below has been approved yet; each item is marked with what is already verified
versus what only the author can decide. No contact details, ORCIDs, contributions, or
approvals have been invented.

**Manuscript:** *Lifted-Product Quantum Codes over Dihedral Group Algebras:
Identification of the Reduced Pair and the Status of the Distance Bound* —
Arun Kumar Yadav, School of Basic and Applied Sciences, K.R. Mangalam University,
Gurugram, Haryana, India (already incorporated in the cover letter, keywords file, and
manuscript title page).

---

## Decision 1 — Author e-mail address ⬜ REQUIRED

- **Status:** not provided; placeholder retained in `COVER_LETTER.md` (signature block).
- **Action:** provide the corresponding e-mail to be printed in the cover letter and
  entered in the journal's submission form.
- **This cannot be filled by the package** — it is personal information only the author
  has.

## Decision 2 — CRediT contribution statement ⬜ PROPOSED DRAFT — CONFIRM OR EDIT

- **Status:** not supplied with the original metadata. A reasonable statement for a
  sole author is **proposed below** — it must be confirmed or corrected by the author
  before use (contribution categories must reflect what actually happened):

> **PROPOSED (not yet approved):** *CRediT authorship contribution statement:*
> **Arun Kumar Yadav** — Conceptualization, Methodology, Software, Formal analysis,
> Investigation, Validation, Data curation, Writing – original draft, Writing – review
> & editing, Visualization, Project administration.

- **Action:** confirm, edit, or replace the categories; the confirmed text goes into
  `COVER_LETTER.md` (Author contributions) and/or the journal's submission form.

## Decision 3 — Companion-paper citation ⬜ IDENTIFIED — APPROVAL NEEDED

- **Status:** the manuscript's phrase "the accompanying manuscript" (8 passages, source
  untouched) has been identified and verified from the project source PDF (page 1) and
  the publisher's page:

  > N. Willenborg, M. Borello, A.-L. Horlemann, and H. Islam, *Dihedral quantum codes*,
  > Journal of Algebra and Its Applications **24** (2025), no. 13–14, 2541028.
  > DOI: 10.1142/S0219498825410282 · preprint: arXiv:2310.15092 [quant-ph].

- **Ready-made entries (approve before use):**

  LaTeX (for `manuscript/main.tex`, `thebibliography`):
  ```latex
  \bibitem{WillBorHorIsl25}
  N.~Willenborg, M.~Borello, A.-L.~Horlemann, and H.~Islam,
  Dihedral quantum codes, J.~Algebra Appl.~24 (2025), no.~13--14, 2541028.
  ```

  BibTeX:
  ```bibtex
  @article{WillBorHorIsl25,
    author  = {Willenborg, Nadja and Borello, Martino and Horlemann, Anna-Lena and Islam, Habibul},
    title   = {Dihedral quantum codes},
    journal = {Journal of Algebra and Its Applications},
    volume  = {24},
    number  = {13--14},
    pages   = {2541028},
    year    = {2025},
    doi     = {10.1142/S0219498825410282},
    note    = {arXiv:2310.15092 [quant-ph]}
  }
  ```

- **Action:** (a) confirm this is the intended manuscript; (b) approve adding the entry
  to the bibliography and citing it at first use (a one-line source edit — no theorem,
  proof, or result text is affected). Nothing was added to the manuscript without
  approval.

## Decision 4 — Journal selection ⬜ PENDING (no journal selected)

Neutral comparison of the five shortlisted journals (verified facts only; full details
in `JOURNAL_SHORTLIST.md`). **No selection is made here.**

| Journal | Publisher | Scope fit for this manuscript | Indexing (official) | Fees (official) |
|---|---|---|---|---|
| Advances in Mathematics of Communications | AIMS | **Closest match** — official scope names both algebraic coding/finite fields and quantum error-correcting codes | SCIE, Scopus, INSPEC, MathSciNet, zbMATH | subscription free; optional OA 1,800 USD |
| Designs, Codes and Cryptography | Springer | Algebraic/finite-field coding core; quantum angle secondary | SCIE, Scopus, Compendex | subscription free; optional OA £2,390/$3,290/€2,690 |
| Quantum Information Processing | Springer | Quantum error correction explicit; algebraic machinery secondary | SCIE, Scopus, Compendex | subscription free; optional OA £2,190/$3,090/€2,490 |
| Finite Fields and Their Applications | Elsevier | Finite fields + algebraic coding; quantum angle secondary | SCIE, Scopus | subscription free; optional OA ≈ USD 3,240 |
| IEEE Trans. Inf. Theory | IEEE | In scope but **ambitious** (strong-contribution bar, exclusivity clause, strict format) | SCIE, Scopus | traditional free; optional OA 2,800 USD |

- **Action:** choose one (or an ordered sequence); then the package is converted to
  that journal's template and its submission-form requirements are applied.

## Decision 5 — ORCID ⬜ OPTIONAL / JOURNAL-DEPENDENT

- **Status:** none provided and none invented.
- **Action:** if the chosen journal's form requires an ORCID, register/Supply it at
  submission (free at orcid.org). Not needed for the generic package itself.

## Decision 6 — Repository / data availability ✅ URL VERIFIED — DOI OPTIONAL

- **Status:** the data/code statement already uses the verified **public** repository:
  `https://github.com/arunyadav0307-stack/Dihedral-Quantum-Codes` (public visibility
  confirmed via the GitHub API).
- **Optional action:** archive a snapshot (e.g., Zenodo) to obtain a citable DOI — not
  required for submission.

---

## Summary — what blocks actual submission

| # | Item | Blocks submission? |
|---|---|---|
| 1 | E-mail | **Yes — hard requirement** |
| 2 | CRediT (confirm proposed draft) | Yes, at journals that require it |
| 3 | Companion citation (approve + one-line bib edit) | Yes — referees need to consult it |
| 4 | Journal selection | Yes — no target chosen yet |
| 5 | ORCID | Only if the chosen journal requires it |
| 6 | Repository DOI | No (optional) |

**Confirmed already (no decision needed):** author name/affiliation, funding ("This
research received no external funding."), COI ("The author declares no conflict of
interest."), public repository URL, all mathematical content (T31 decision A), and the
journal-neutral package structure.

*No item on this sheet has been approved yet; approval is recorded only when the author
confirms it.*
