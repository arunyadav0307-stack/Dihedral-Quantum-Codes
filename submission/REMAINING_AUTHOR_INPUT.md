# Remaining Author Input — required before journal submission

> **Consolidated for action in `AUTHOR_FINAL_DECISION_SHEET.md`** — that sheet holds
> the proposed CRediT draft, the ready-made companion citation (LaTeX + BibTeX), and a
> neutral journal comparison; this file remains the plain list of what is missing.

This file lists **only** the information that cannot be completed without the author.
Everything else in the package is finalized: author name/affiliation, funding and COI
declarations, verified public repository URL, and the identified companion-manuscript
citation (item 4 below — identification done; only the author's confirmation and the
bibliography edit remain).

## 1. E-mail address — REQUIRED before submission

- Needed for the cover-letter signature (`COVER_LETTER.md`) and every journal's
  submission form.
- Not provided and **not invented**. Placeholder retained in the cover letter.

## 2. ORCID — required only if the chosen journal demands it

- Some journals require an ORCID for all authors; most others do not (this is
  journal-dependent, not a generic-package requirement).
- ORCIDs are author-registered (free, orcid.org) — none was invented. Supply when the
  target journal's form asks for it.

## 3. CRediT author-contribution statement — required by many journals' submission forms

- The provided metadata contains no contribution information, so none was written.
- A fill-in template for the single author is retained in `COVER_LETTER.md`
  (Author contributions section). Provide the actual categories before submission if the
  journal's form requires them.

## 4. Companion-manuscript citation — author confirmation + one bibliography edit

- The manuscript repeatedly says "the accompanying manuscript" (8 passages; source left
  untouched — nothing removed or rewritten).
- **Identification (verified, not invented):** from the project source file
  (`Di heral.pdf`, page 1: arXiv:2310.15092v3) and the publisher's page:
  > N. Willenborg, M. Borello, A.-L. Horlemann, and H. Islam, *Dihedral quantum codes*,
  > Journal of Algebra and Its Applications **24** (2025), no. 13–14, 2541028.
  > DOI: 10.1142/S0219498825410282 · preprint arXiv:2310.15092 [quant-ph].
- **Author action:** confirm this is the intended manuscript, then add it to
  `manuscript/main.tex`'s bibliography and cite it (at least at first use). Ready-to-use
  entry:
  ```latex
  \bibitem{WillBorHorIsl25}
  N.~Willenborg, M.~Borello, A.-L.~Horlemann, and H.~Islam,
  Dihedral quantum codes, J.~Algebra Appl.~24 (2025), no.~13--14, 2541028.
  ```

## 5. Archival DOI — OPTIONAL (not required)

- The data/code statement already uses the **verified public** repository URL:
  `https://github.com/arunyadav0307-stack/Dihedral-Quantum-Codes`.
- Optionally archive a snapshot (e.g., Zenodo) for a citable DOI — not required for
  submission.

## 6. Journal selection — pending decision (by design)

- No journal has been selected; `JOURNAL_SHORTLIST.md` is background comparison only.
- After choosing, apply that journal's template and submission-form requirements
  (this is a decision, not missing information).
